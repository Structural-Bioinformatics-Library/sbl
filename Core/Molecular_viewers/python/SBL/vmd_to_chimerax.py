"""Convert the VMD scripts of an SBL post-analysis into one ChimeraX script.

The VMD scripts written by the SBL (``post/*.vmd``, sourced in dictionary order by the
VMD plugins) define what a plugin shows: one VMD molecule per item (structure, chain,
interface, graph...), with its representations, graphics and on/off state. The ChimeraX
plugins show the same scene: the scripts are run in a safe Tcl interpreter in which the
VMD commands (``mol``, ``graphics``, ``atomselect``, ``measure``...) record the scene, and
the final scene is written as a ChimeraX Python script:

- each VMD molecule becomes one top-level ChimeraX model with the same name, shown or
  hidden as in VMD (``mol off``);
- its representations become displayed atoms (VDW, CPK, Licorice, Lines) or cartoons
  (NewCartoon, NewRibbons), colored as in VMD (ColorID, Chain, ResID, Name, Beta...);
  ChimeraX has one style per atom, so a later representation wins on shared atoms;
- its graphics (cylinders, spheres, triangles) become submodels (instanced shapes, one mesh), its texts 3D labels;
- molecules showing no atom (graph, surfaces) are plain models holding their graphics;
- atom moves (``moveby``, ``move`` with ``measure fit``) and radii are applied as in VMD.

VMD atom selections are evaluated on the atoms of the structure files (for ``$sel num``,
``measure`` and moves) and translated into ChimeraX atom specifications.

Usage: ``convert_post_dir(post_dir)`` writes ``post_dir/1_chimerax.py`` (open it in ChimeraX
with ``open 1_chimerax.py``) and the graphics arrays in ``post_dir/1_chimerax_graphics/*.npz``.
"""

from __future__ import annotations

import math
import os
import re
import tkinter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

import numpy as np

# --- VMD colors -------------------------------------------------------------------------------

VMD_COLOR_NAMES = [
    "blue", "red", "gray", "orange", "yellow", "tan", "silver", "green", "white", "pink",
    "cyan", "purple", "lime", "mauve", "ochre", "iceblue", "black", "yellow2", "yellow3", "green2",
    "green3", "cyan2", "cyan3", "blue2", "blue3", "violet", "violet2", "magenta", "magenta2", "red2",
    "red3", "orange2", "orange3",
]
VMD_COLORS = [
    (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.35, 0.35, 0.35), (1.0, 0.5, 0.0), (1.0, 1.0, 0.0),
    (0.5, 0.5, 0.2), (0.6, 0.6, 0.6), (0.0, 1.0, 0.0), (1.0, 1.0, 1.0), (1.0, 0.6, 0.6),
    (0.25, 0.75, 0.75), (0.65, 0.0, 0.65), (0.5, 0.9, 0.4), (0.9, 0.4, 0.7), (0.5, 0.3, 0.0),
    (0.5, 0.5, 0.75), (0.0, 0.0, 0.0), (0.88, 0.97, 0.02), (0.55, 0.9, 0.02), (0.0, 0.9, 0.04),
    (0.0, 0.9, 0.5), (0.0, 0.88, 1.0), (0.0, 0.76, 1.0), (0.02, 0.38, 0.67), (0.01, 0.04, 0.93),
    (0.27, 0.0, 0.98), (0.45, 0.0, 0.9), (0.9, 0.0, 0.9), (1.0, 0.0, 0.66), (0.98, 0.0, 0.23),
    (0.81, 0.0, 0.0), (0.89, 0.35, 0.0), (0.96, 0.72, 0.0),
]
# Default colors of the Name category (first letter of the atom name)
VMD_NAME_COLORS = {"C": 10, "N": 0, "O": 1, "S": 4, "H": 8, "P": 5}
VMD_TRANSPARENT_OPACITY = 0.3
VMD_COLOR_SCALES = {  # low, middle, high
    "RWB": ((1, 0, 0), (1, 1, 1), (0, 0, 1)), "BWR": ((0, 0, 1), (1, 1, 1), (1, 0, 0)),
    "RGryB": ((1, 0, 0), (0.5, 0.5, 0.5), (0, 0, 1)), "BGryR": ((0, 0, 1), (0.5, 0.5, 0.5), (1, 0, 0)),
    "RGB": ((1, 0, 0), (0, 1, 0), (0, 0, 1)), "BGR": ((0, 0, 1), (0, 1, 0), (1, 0, 0)),
    "RWG": ((1, 0, 0), (1, 1, 1), (0, 1, 0)), "GWR": ((0, 1, 0), (1, 1, 1), (1, 0, 0)),
    "GWB": ((0, 1, 0), (1, 1, 1), (0, 0, 1)), "BWG": ((0, 0, 1), (1, 1, 1), (0, 1, 0)),
    "BlkW": ((0, 0, 0), (0.5, 0.5, 0.5), (1, 1, 1)), "WBlk": ((1, 1, 1), (0.5, 0.5, 0.5), (0, 0, 0)),
}


def color_rgb(color: str) -> tuple[float, float, float]:
    """RGB of a VMD color (name or color id)."""
    token = str(color).strip()
    if re.fullmatch(r"\d+", token):
        return VMD_COLORS[int(token) % len(VMD_COLORS)]
    if token in VMD_COLOR_NAMES:
        return VMD_COLORS[VMD_COLOR_NAMES.index(token)]
    raise VMDError(f"unknown VMD color {color!r}")


class VMDError(Exception):
    """A VMD command the converter does not support."""


# --- atoms ------------------------------------------------------------------------------------

PROTEIN_BACKBONE = {"N", "CA", "C", "O", "OT1", "OT2", "OXT"}
WATER_NAMES = {"HOH", "WAT", "H2O", "TIP3", "TIP4", "SOL", "SPC", "DOD"}


@dataclass
class Atoms:
    """Atoms of a structure file (first model), with the attributes used by VMD selections."""

    chain: np.ndarray
    resid: np.ndarray
    insertion: np.ndarray
    resname: np.ndarray
    name: np.ndarray
    element: np.ndarray
    beta: np.ndarray
    occupancy: np.ndarray
    serial: np.ndarray
    coords: np.ndarray

    def __len__(self) -> int:
        return len(self.name)

    def subset(self, mask: np.ndarray) -> "Atoms":
        return Atoms(**{k: getattr(self, k)[mask].copy() for k in self.__dataclass_fields__})

    def copy(self) -> "Atoms":
        return self.subset(np.ones(len(self), bool))

    def protein_mask(self) -> np.ndarray:
        keys = list(zip(self.chain, self.resid, self.insertion, self.resname))
        names: dict[tuple, set] = {}
        for key, atom_name in zip(keys, self.name):
            names.setdefault(key, set()).add(atom_name)
        protein = {k for k, n in names.items() if {"N", "CA", "C"} <= n and n & {"O", "OT1", "OXT"}}
        return np.fromiter((k in protein for k in keys), bool, len(keys))


def read_pdb(path: Path) -> Atoms:
    rows = []
    with open(path, encoding="utf-8", errors="ignore") as stream:
        for line in stream:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name = line[12:16].strip()
            element = line[76:78].strip() or re.sub(r"[^A-Za-z]", "", name)[:1]
            try:
                serial = int(line[6:11])
            except ValueError:
                serial = len(rows) + 1
            rows.append((line[21:22].strip(), int(line[22:26]), line[26:27].strip(), line[17:21].strip(), name,
                         element.capitalize(), _float(line[60:66]), _float(line[54:60]), serial,
                         float(line[30:38]), float(line[38:46]), float(line[46:54])))
    cols = list(zip(*rows)) if rows else [()] * 12
    return Atoms(chain=np.array(cols[0], dtype=object), resid=np.array(cols[1], dtype=int),
                 insertion=np.array(cols[2], dtype=object), resname=np.array(cols[3], dtype=object),
                 name=np.array(cols[4], dtype=object), element=np.array(cols[5], dtype=object),
                 beta=np.array(cols[6], dtype=float), occupancy=np.array(cols[7], dtype=float),
                 serial=np.array(cols[8], dtype=int),
                 coords=np.array(list(zip(cols[9], cols[10], cols[11])), dtype=float).reshape(-1, 3))


def _float(text: str) -> float:
    try:
        return float(text)
    except ValueError:
        return 0.0


# --- VMD atom selections ----------------------------------------------------------------------

_SINGLE = {"all", "none", "protein", "backbone", "water", "waters", "hydrogen", "noh", "sidechain", "hetero"}
_STRING_KEYS = {"chain", "resname", "name", "type", "element"}
_NUMERIC_KEYS = {"resid", "index", "serial", "beta", "occupancy", "x", "y", "z", "residue"}
_OPS = {"<": np.less, "<=": np.less_equal, ">": np.greater, ">=": np.greater_equal, "==": np.equal,
        "!=": np.not_equal, "lt": np.less, "le": np.less_equal, "gt": np.greater, "ge": np.greater_equal,
        "eq": np.equal, "ne": np.not_equal}
_RESERVED = {"and", "or", "not", "(", ")"}
_SIMPLE_KEYS = {"chain", "resid", "resname", "name", "element"}


def _tokenize(text: str) -> list[str]:
    return re.findall(r'"[^"]*"|\'[^\']*\'|<=|>=|==|!=|[()<>]|[^\s()<>=!"\']+', text)


class Selection:
    """A parsed VMD atom selection: evaluated on Atoms, or written as a ChimeraX atom spec."""

    def __init__(self, text: str):
        self.text = " ".join(str(text).split())
        self._tokens = _tokenize(self.text)
        self._pos = 0
        self.tree = ("all",) if not self._tokens else self._or()
        if self._pos != len(self._tokens):
            raise VMDError(f"cannot parse the VMD selection {text!r}")

    # parser
    def _peek(self) -> str | None:
        return self._tokens[self._pos] if self._pos < len(self._tokens) else None

    def _next(self) -> str:
        token = self._peek()
        if token is None:
            raise VMDError(f"incomplete VMD selection {self.text!r}")
        self._pos += 1
        return token

    def _or(self):
        terms = [self._and()]
        while self._peek() == "or":
            self._next()
            terms.append(self._and())
        return terms[0] if len(terms) == 1 else ("or", terms)

    def _and(self):
        terms = [self._not()]
        while self._peek() == "and":
            self._next()
            terms.append(self._not())
        return terms[0] if len(terms) == 1 else ("and", terms)

    def _not(self):
        if self._peek() == "not":
            self._next()
            return ("not", self._not())
        return self._primary()

    def _primary(self):
        token = self._next()
        if token == "(":
            tree = self._or()
            if self._next() != ")":
                raise VMDError(f"unbalanced parentheses in {self.text!r}")
            return tree
        if token in _SINGLE:
            return ("flag", "water" if token == "waters" else token)
        if token in _STRING_KEYS | _NUMERIC_KEYS:
            if self._peek() in _OPS:
                op = self._next()
                return ("cmp", token, op, float(self._next()))
            values = []
            while self._peek() is not None and self._peek() not in _RESERVED:
                value = self._next().strip("\"'")
                if self._peek() == "to" and token in _NUMERIC_KEYS:
                    self._next()
                    values.append((float(value), float(self._next())))
                else:
                    values.append(value)
            if not values:
                raise VMDError(f"no value for {token!r} in {self.text!r}")
            return ("values", token, values)
        raise VMDError(f"unsupported VMD selection keyword {token!r} in {self.text!r}")

    # evaluation
    def mask(self, atoms: Atoms) -> np.ndarray:
        return self._eval(self.tree, atoms)

    def _eval(self, tree, atoms: Atoms) -> np.ndarray:
        kind = tree[0]
        n = len(atoms)
        if kind == "or":
            out = np.zeros(n, bool)
            for t in tree[1]:
                out |= self._eval(t, atoms)
            return out
        if kind == "and":
            out = np.ones(n, bool)
            for t in tree[1]:
                out &= self._eval(t, atoms)
            return out
        if kind == "not":
            return ~self._eval(tree[1], atoms)
        if kind == "all":
            return np.ones(n, bool)
        if kind == "flag":
            flag = tree[1]
            if flag == "all":
                return np.ones(n, bool)
            if flag == "none":
                return np.zeros(n, bool)
            if flag == "protein":
                return atoms.protein_mask()
            if flag == "backbone":
                return atoms.protein_mask() & np.isin(atoms.name, list(PROTEIN_BACKBONE))
            if flag == "sidechain":
                return atoms.protein_mask() & ~np.isin(atoms.name, list(PROTEIN_BACKBONE)) & (atoms.element != "H")
            if flag == "water":
                return np.isin(atoms.resname, list(WATER_NAMES))
            if flag == "hydrogen":
                return atoms.element == "H"
            if flag == "noh":
                return atoms.element != "H"
            if flag == "hetero":
                return ~atoms.protein_mask() & ~np.isin(atoms.resname, list(WATER_NAMES))
        if kind == "values":
            key, values = tree[1], tree[2]
            column = self._column(key, atoms)
            out = np.zeros(n, bool)
            for v in values:
                if isinstance(v, tuple):
                    out |= (column >= v[0]) & (column <= v[1])
                elif key in _NUMERIC_KEYS:
                    out |= column == float(v)
                else:
                    out |= column == v
            return out
        if kind == "cmp":
            return _OPS[tree[2]](self._column(tree[1], atoms), tree[3])
        raise VMDError(f"cannot evaluate {tree!r}")

    @staticmethod
    def _column(key: str, atoms: Atoms) -> np.ndarray:
        if key == "type":
            return atoms.name
        if key == "index":
            return np.arange(len(atoms))
        if key in ("x", "y", "z"):
            return atoms.coords[:, "xyz".index(key)]
        if key == "residue":
            raise VMDError("the VMD keyword 'residue' is not supported")
        return getattr(atoms, key)

    # ChimeraX atom specification ('' means all atoms of the structure, None no atom)
    def chimerax_spec(self) -> str | None:
        return self._spec(self.tree)

    def chimerax_target(self):
        """The atoms for the ChimeraX script: an atom specification (see chimerax_spec) or, for atoms
        listed one by one ('(chain A and resid 5 and name CB) or ...'), [[chain, number, [names]], ...],
        and for one value per keyword ('element C and name CB'), {keyword: value}: both are matched
        directly (evaluating an atom specification is slow when done hundreds of times)."""
        tree = self.tree
        terms = tree[1] if tree[0] == "and" else [tree]
        if all(t[0] == "values" and t[1] in _SIMPLE_KEYS and len(t[2]) == 1 and not isinstance(t[2][0], tuple)
               for t in terms) and len({t[1] for t in terms}) == len(terms):
            return {t[1]: (int(float(t[2][0])) if t[1] == "resid" else t[2][0]) for t in terms}
        if tree[0] == "or" and len(tree[1]) > 3 and _grouped_or_terms(tree[1]) is not None:
            groups: dict[tuple[str, int], list[str]] = {}
            for t in tree[1]:
                parts = {sub[1]: sub[2][0] for sub in t[1]}
                names = groups.setdefault((parts["chain"], int(float(parts["resid"]))), [])
                if parts["name"] not in names:
                    names.append(parts["name"])
            return [[chain, resid, names] for (chain, resid), names in groups.items()]
        return self.chimerax_spec()

    def _spec(self, tree) -> str | None:
        kind = tree[0]
        if kind == "or":
            parts = []
            for spec in _grouped_or_terms(tree[1]) or [self._spec(t) for t in tree[1]]:
                if spec == "":
                    return ""
                if spec is not None:
                    parts.append(spec)
            return None if not parts else parts[0] if len(parts) == 1 else " | ".join(f"( {p} )" for p in parts)
        if kind == "and":
            parts = []
            for t in tree[1]:
                spec = self._spec(t)
                if spec is None:
                    return None
                if spec != "":
                    parts.append(spec)
            return "" if not parts else parts[0] if len(parts) == 1 else " & ".join(f"( {p} )" for p in parts)
        if kind == "not":
            spec = self._spec(tree[1])
            return None if spec == "" else "" if spec is None else f"~( {spec} )"
        if kind == "all":
            return ""
        if kind == "flag":
            return {"all": "", "none": None, "protein": "protein", "backbone": "protein & backbone",
                    "sidechain": "protein & sidechain & ~H", "water": "solvent", "hydrogen": "H",
                    "noh": "~H", "hetero": "~protein & ~solvent"}[tree[1]]
        if kind == "values":
            key, values = tree[1], tree[2]
            if key == "chain":
                return "/" + ",".join(values)
            if key == "resid":
                return ":" + ",".join(_ranges(values))
            if key == "resname":
                return ":" + ",".join(values)
            if key in ("name", "type"):
                return "@" + ",".join(values)
            if key == "element":
                return " | ".join(f"@@element={v.capitalize()}" for v in values)
            if key == "serial":
                return " | ".join(
                    f"@@serial_number>={v[0]:g} & @@serial_number<={v[1]:g}" if isinstance(v, tuple)
                    else f"@@serial_number={v}" for v in values)
            if key in ("beta", "occupancy"):
                attr = "bfactor" if key == "beta" else "occupancy"
                return " | ".join(f"( @@{attr}>={v[0]:g} & @@{attr}<={v[1]:g} )" if isinstance(v, tuple)
                                  else f"@@{attr}={v}" for v in values)
            raise VMDError(f"the VMD keyword {key!r} has no ChimeraX equivalent")
        if kind == "cmp":
            key, op, value = tree[1], tree[2], tree[3]
            attr = {"beta": "bfactor", "occupancy": "occupancy", "serial": "serial_number"}.get(key)
            op = {"lt": "<", "le": "<=", "gt": ">", "ge": ">=", "eq": "=", "ne": "!=", "==": "="}.get(op, op)
            if key == "resid":
                return f"::number{op}{value:g}"
            if attr is None:
                raise VMDError(f"the VMD comparison on {key!r} has no ChimeraX equivalent")
            return f"@@{attr}{op}{value:g}"
        raise VMDError(f"cannot write {tree!r} as a ChimeraX specification")


def _ranges(values: Iterable) -> list[str]:
    """resid values and (low, high) ranges as ChimeraX residue ranges (consecutive numbers merged)."""
    numbers, out = [], []
    for v in values:
        if isinstance(v, tuple):
            out.append(f"{v[0]:g}-{v[1]:g}")
        else:
            numbers.append(int(float(v)))
    numbers = sorted(set(numbers))
    i = 0
    while i < len(numbers):
        j = i
        while j + 1 < len(numbers) and numbers[j + 1] == numbers[j] + 1:
            j += 1
        out.append(str(numbers[i]) if i == j else f"{numbers[i]}-{numbers[j]}")
        i = j + 1
    return out


def _grouped_or_terms(terms) -> list[str] | None:
    """'(chain A and resid 5 and name CB) or ...' (atoms listed one by one) as one spec per residue."""
    groups: dict[tuple[str, int], list[str]] = {}
    for t in terms:
        if t[0] != "and" or len(t[1]) != 3:
            return None
        parts = {sub[1]: sub[2] for sub in t[1] if sub[0] == "values" and len(sub[2]) == 1}
        if set(parts) != {"chain", "resid", "name"} or isinstance(parts["resid"][0], tuple):
            return None
        names = groups.setdefault((parts["chain"][0], int(float(parts["resid"][0]))), [])
        if parts["name"][0] not in names:
            names.append(parts["name"][0])
    return [f"/{chain}:{resid}@{','.join(names)}" for (chain, resid), names in groups.items()]


# --- scene ------------------------------------------------------------------------------------

STYLES = {  # VMD representation -> ChimeraX style
    "newcartoon": "cartoon", "cartoon": "cartoon", "newribbons": "cartoon", "ribbons": "cartoon",
    "tube": "cartoon", "trace": "cartoon", "vdw": "sphere", "cpk": "ball", "licorice": "stick",
    "bonds": "stick", "lines": "line", "dynamicbonds": "line", "hbonds": "line", "points": "sphere",
    "surf": "surface", "msms": "surface", "quicksurf": "surface", "nanoshaper": "surface",
}


@dataclass
class Rep:
    style: str = "Lines"
    selection: str = "all"
    color: tuple = ("Name",)
    material: str = "Opaque"
    shown: bool = True
    scale: tuple | None = None

    def copy(self) -> "Rep":
        return Rep(self.style, self.selection, self.color, self.material, self.shown, self.scale)


@dataclass
class Origin:
    """How a molecule's atoms are obtained: a file, or a subset of another molecule (writepdb)."""

    path: Path
    parent: "Origin | None" = None
    parent_ops: list = field(default_factory=list)
    spec: str | None = ""


@dataclass
class Molecule:
    id: int
    name: str
    origin: Origin | None
    atoms: Atoms | None
    reps: list
    visible: bool = True
    ops: list = field(default_factory=list)          # ('move', spec, R, t) | ('radius', spec, value)
    cylinders: list = field(default_factory=list)    # (x1, y1, z1, x2, y2, z2, radius, r, g, b, a)
    spheres: list = field(default_factory=list)      # (x, y, z, radius, r, g, b, a)
    triangles: list = field(default_factory=list)    # (x1, y1, z1, x2, y2, z2, x3, y3, z3, r, g, b, a)
    labels: list = field(default_factory=list)       # (text, (x, y, z), (r, g, b))
    graphics_color: tuple = VMD_COLORS[0]
    graphics_transparent: bool = False

    def graphics_rgba(self) -> tuple:
        return self.graphics_color + (VMD_TRANSPARENT_OPACITY if self.graphics_transparent else 1.0,)

    def has_graphics(self) -> bool:
        return bool(self.cylinders or self.spheres or self.triangles)


class Scene:
    def __init__(self) -> None:
        self.molecules: dict[int, Molecule] = {}
        self.next_id = 0
        self.top: int | None = None
        self.default_rep = Rep()
        self.background = VMD_COLORS[16]
        self.projection = "perspective"
        self.depthcue = True
        self.scale_method = "RWB"
        self.chain_colors: dict[str, int] = {}
        self.name_colors: dict[str, int] = dict(VMD_NAME_COLORS)
        self.virtual_files: dict[str, Origin] = {}
        self.warnings: list[str] = []

    def molecule(self, ident: str) -> Molecule:
        ident = str(ident).strip()
        if ident == "top":
            if self.top is None:
                raise VMDError("no top molecule")
            return self.molecules[self.top]
        try:
            return self.molecules[int(ident)]
        except (ValueError, KeyError):
            raise VMDError(f"no molecule {ident!r}") from None

    def load(self, path: str, base_dirs: list[Path]) -> Molecule:
        origin = self.virtual_files.get(path)
        atoms = None
        if origin is None:
            resolved = _resolve(path, base_dirs)
            origin = Origin(path=resolved)
            atoms = _read_atoms(resolved, self.warnings)
        else:
            atoms = origin.atoms.copy() if getattr(origin, "atoms", None) is not None else None
        mol = Molecule(id=self.next_id, name=Path(path).name, origin=origin, atoms=atoms,
                       reps=[self.default_rep.copy()])
        if atoms is not None:
            for chain in atoms.chain:
                self.chain_colors.setdefault(chain, len(self.chain_colors) % len(VMD_COLORS))
        self.molecules[mol.id] = mol
        self.next_id += 1
        self.top = mol.id
        return mol

    def new_empty(self, name: str) -> Molecule:
        mol = Molecule(id=self.next_id, name=name, origin=None, atoms=None, reps=[])
        self.molecules[mol.id] = mol
        self.next_id += 1
        self.top = mol.id
        return mol

    def delete(self, ident: str) -> None:
        ids = list(self.molecules) if ident == "all" else [self.molecule(ident).id]
        for i in ids:
            del self.molecules[i]
        if self.top not in self.molecules:
            self.top = max(self.molecules) if self.molecules else None


def _resolve(path: str, base_dirs: list[Path]) -> Path:
    p = Path(path).expanduser()
    if p.is_absolute():
        return p
    for base in base_dirs:
        if (base / p).exists():
            return (base / p).resolve()
    return (base_dirs[0] / p).resolve() if base_dirs else p.resolve()


def _read_atoms(path: Path, warnings: list[str]) -> Atoms | None:
    if path.suffix.lower() in (".pdb", ".ent", ".pqr") and path.is_file():
        try:
            return read_pdb(path)
        except Exception as e:  # unreadable structure: selections are written but not evaluated
            warnings.append(f"cannot read the atoms of {path}: {e}")
            return None
    warnings.append(f"atoms of {path} not read (not a PDB file or missing)")
    return None


# --- Tcl interpreter with the VMD commands ----------------------------------------------------

_SAFE_TCL_WORD = re.compile(r"^[^\s{}\[\]\"\\$;]+$")


def tcl_list(items: Iterable) -> str:
    out = []
    for item in items:
        s = str(item)
        if s and _SAFE_TCL_WORD.match(s):
            out.append(s)
        elif s.count("{") == s.count("}") and not s.endswith("\\"):
            out.append("{" + s + "}")
        else:
            out.append(re.sub(r'([\s{}\[\]"\\$;])', r"\\\1", s))
    return " ".join(out)


class VMDInterpreter:
    """A safe Tcl interpreter where the VMD commands record a Scene."""

    def __init__(self, scene: Scene) -> None:
        self.scene = scene
        self.tcl = tkinter.Tcl()
        self.tcl.eval("interp create -safe vmd")
        self.base_dirs: list[Path] = []
        # Scripts sourced one after the other, as the VMD plugins source post/*.vmd: a script sourcing
        # one of them (for a standalone use) does not source it a second time.
        self.sourced_by_plugin: set[Path] = set()
        self._selections: dict[str, tuple[Molecule, Selection]] = {}
        self._sel_count = 0
        for name in ("mol", "molinfo", "graphics", "draw", "atomselect", "measure", "color", "display",
                     "axes", "material", "label", "render", "animate", "rotate", "translate", "scale",
                     "light", "menu", "puts", "file", "source", "vmd_visualize_sbl_plugin", "exit", "quit",
                     "after", "update", "clock", "open", "glob"):
            self._command(name, getattr(self, f"cmd_{name}", self.cmd_ignore))

    def _command(self, name: str, fn) -> None:
        """Define the VMD command name in the VMD interpreter.

        tkinter drops the message of a Python exception raised in a Tcl callback: the callback
        returns {ok result} or {error message}, and a Tcl procedure turns the latter into an error.
        """
        def call(*args):
            try:
                result = fn(*args)
            except VMDError as e:
                return tcl_list(["error", str(e)])
            except Exception as e:  # reported by Tcl as the error of the VMD command
                return tcl_list(["error", f"{name}: {type(e).__name__}: {e}"])
            return tcl_list(["ok", "" if result is None else str(result)])

        self.tcl.createcommand(f"sbl_py_{name}", call)
        self.tcl.eval(f"proc sbl_{name} {{args}} {{\n"
                      f"    lassign [sbl_py_{name} {{*}}$args] status result\n"
                      f"    if {{$status eq \"error\"}} {{return -code error $result}}\n"
                      f"    return $result\n}}")
        self.tcl.eval(f"interp alias vmd {name} {{}} sbl_{name}")

    def split(self, text: str) -> tuple:
        return tuple(self.tcl.splitlist(text))

    def source(self, path: Path) -> None:
        self.base_dirs = [path.parent, path.parent.parent, Path.cwd()]
        script = path.read_text(encoding="utf-8", errors="ignore")
        previous = self.tcl.call("interp", "eval", "vmd", "info script")
        self.tcl.call("interp", "eval", "vmd", tcl_list(["info", "script", str(path)]))
        try:
            self.tcl.call("interp", "eval", "vmd", script)
        except tkinter.TclError as e:
            info = self.tcl.call("interp", "eval", "vmd", "set ::errorInfo")
            where = " | ".join(line.strip() for line in str(info).splitlines()[:4])
            self.scene.warnings.append(f"{path.name}: stopped at a VMD error: {e} ({where})")
        finally:
            self.tcl.call("interp", "eval", "vmd", tcl_list(["info", "script", str(previous)]))

    # generic
    def cmd_ignore(self, *args):
        return ""

    def cmd_puts(self, *args):
        return ""

    def cmd_clock(self, *args):
        return "0"

    def cmd_file(self, sub, *args):
        if sub == "exists":
            found = args[-1] in self.scene.virtual_files or _resolve(args[-1], self.base_dirs).exists()
            return "1" if found else "0"
        if sub in ("delete", "mkdir"):
            return ""
        if sub == "tail":
            return os.path.basename(args[0])
        if sub == "dirname":
            return os.path.dirname(args[0]) or "."
        if sub == "rootname":
            return os.path.splitext(args[0])[0]
        if sub == "extension":
            return os.path.splitext(args[0])[1]
        if sub == "join":
            return os.path.join(*args)
        if sub == "normalize":
            return str(_resolve(args[0], self.base_dirs))
        if sub == "isfile":
            return "1" if _resolve(args[0], self.base_dirs).is_file() else "0"
        raise VMDError(f"'file {sub}' is not supported")

    def cmd_open(self, path, mode="r", *args):
        """Read-only open: the channel is opened here and given to the VMD interpreter."""
        if mode not in ("r", "RDONLY"):
            raise VMDError(f"files are opened read-only (mode {mode!r})")
        resolved = _resolve(path, self.base_dirs)
        channel = self.tcl.call("open", str(resolved), "r")
        self.tcl.call("interp", "transfer", "", channel, "vmd")
        return channel

    def cmd_glob(self, *args):
        import glob as _glob
        directory, patterns, nocomplain, i = None, [], False, 0
        while i < len(args):
            a = args[i]
            if a == "-nocomplain":
                nocomplain = True
            elif a in ("-directory", "-path", "-types"):
                if a == "-directory":
                    directory = args[i + 1]
                i += 1
            elif a == "--":
                patterns.extend(args[i + 1:])
                break
            else:
                patterns.append(a)
            i += 1
        base = Path(directory) if directory else (self.base_dirs[0] if self.base_dirs else Path.cwd())
        matches = []
        for pattern in patterns:
            full = pattern if os.path.isabs(pattern) else str(base / pattern)
            matches.extend(sorted(_glob.glob(full)))
        if not matches and not nocomplain:
            raise VMDError(f"no files matched glob patterns {' '.join(patterns)!r}")
        return tcl_list(matches)

    def cmd_source(self, path):
        nested = _resolve(path, self.base_dirs)
        if nested in self.sourced_by_plugin:
            return ""
        saved = self.base_dirs
        self.source(nested)
        self.base_dirs = saved

    # mol
    def cmd_mol(self, sub, *args):
        sc = self.scene
        if sub == "new":
            return sc.load(args[0], self.base_dirs).id
        if sub == "load":
            return sc.load(args[1], self.base_dirs).id
        if sub == "addfile":
            sc.warnings.append("mol addfile (trajectory frames) is not converted")
            return ""
        if sub == "delete":
            sc.delete(args[0])
            return ""
        if sub == "rename":
            sc.molecule(args[0]).name = " ".join(args[1:])
            return ""
        if sub == "top":
            sc.top = sc.molecule(args[0]).id
            return ""
        if sub in ("off", "on"):
            sc.molecule(args[0]).visible = sub == "on"
            return ""
        if sub == "representation":
            sc.default_rep.style = " ".join(args)
            return ""
        if sub == "selection":
            sc.default_rep.selection = " ".join(args)
            return ""
        if sub == "color":
            sc.default_rep.color = self._color_method(args)
            return ""
        if sub == "material":
            sc.default_rep.material = args[0]
            return ""
        if sub == "addrep":
            sc.molecule(args[0]).reps.append(sc.default_rep.copy())
            return ""
        if sub == "delrep":
            reps = sc.molecule(args[1]).reps
            if int(args[0]) < len(reps):
                del reps[int(args[0])]
            return ""
        if sub in ("modselect", "modstyle", "modcolor", "modmaterial"):
            rep = self._rep(args[1], args[0])
            value = " ".join(args[2:])
            if sub == "modselect":
                rep.selection = value
            elif sub == "modstyle":
                rep.style = value
            elif sub == "modcolor":
                rep.color = self._color_method(args[2:])
            else:
                rep.material = value
            return ""
        if sub == "showrep":
            self._rep(args[0], args[1]).shown = args[2] in ("1", "on", "yes", "true")
            return ""
        if sub == "scaleminmax":
            self._rep(args[0], args[1]).scale = (float(args[2]), float(args[3]))
            return ""
        if sub in ("fix", "free", "active", "inactive", "smoothrep", "drawframes", "list", "default",
                   "selupdate", "colupdate", "reanalyze", "bondsrecalc", "ssrecalc"):
            return ""
        raise VMDError(f"'mol {sub}' is not supported")

    def _rep(self, mol_ident, rep_index) -> Rep:
        reps = self.scene.molecule(mol_ident).reps
        i = int(rep_index)
        if i >= len(reps):
            raise VMDError(f"no representation {i} in molecule {mol_ident}")
        return reps[i]

    def _color_method(self, args) -> tuple:
        words = []
        for a in args:
            words.extend(self.split(a))
        if not words:
            raise VMDError("missing coloring method")
        method = words[0]
        if method.lower() == "colorid":
            return ("ColorID", int(words[1]))
        return (method,)

    def cmd_molinfo(self, *args):
        sc = self.scene
        if not args:
            raise VMDError("molinfo needs arguments")
        if args == ("top",):
            return -1 if sc.top is None else sc.top
        if args[0] == "num":
            return len(sc.molecules)
        if args[0] == "list":
            return tcl_list(sorted(sc.molecules))
        if args[0] == "index":
            return sorted(sc.molecules)[int(args[1])]
        mol = sc.molecule(args[0])
        if len(args) >= 3 and args[1] == "get":
            values = [self._molinfo_value(mol, key) for key in self.split(args[2])]
            return values[0] if len(values) == 1 else tcl_list(values)
        raise VMDError(f"'molinfo {' '.join(args)}' is not supported")

    def _molinfo_value(self, mol: Molecule, key: str) -> str:
        if key == "filename":
            return tcl_list([str(mol.origin.path)] if mol.origin else [])
        if key == "name":
            return mol.name
        if key == "numreps":
            return str(len(mol.reps))
        if key == "numatoms":
            return str(len(mol.atoms) if mol.atoms is not None else 0)
        if key == "id":
            return str(mol.id)
        if key == "drawn":
            return "1" if mol.visible else "0"
        if key in ("top", "active"):
            return "1" if key == "active" or mol.id == self.scene.top else "0"
        raise VMDError(f"'molinfo get {key}' is not supported")

    # graphics
    def cmd_draw(self, *args):
        return self.cmd_graphics("top", *args)

    def cmd_graphics(self, ident, sub, *args):
        mol = self.scene.molecule(ident)
        opts = self._options(args)
        if sub == "color":
            mol.graphics_color = color_rgb(args[0])
        elif sub == "material":
            mol.graphics_transparent = args[0].lower().startswith("transp") or args[0] == "Glass"
        elif sub in ("materials", "resolution"):
            pass
        elif sub == "delete":
            if args and args[0] == "all":
                for items in (mol.cylinders, mol.spheres, mol.triangles, mol.labels):
                    items.clear()
        elif sub == "text":
            mol.labels.append((args[1], self._point(args[0]), mol.graphics_color))
        elif sub in ("cylinder", "line", "cone"):  # cones are drawn as cylinders
            p1, p2 = self._point(args[0]), self._point(args[1])
            radius = 0.02 * float(opts.get("width", 1)) if sub == "line" else float(opts.get("radius", 1.0))
            mol.cylinders.append(p1 + p2 + (radius,) + mol.graphics_rgba())
        elif sub in ("sphere", "point"):
            radius = 0.1 if sub == "point" else float(opts.get("radius", 1.0))
            mol.spheres.append(self._point(args[0]) + (radius,) + mol.graphics_rgba())
        elif sub in ("triangle", "trinorm", "tricolor"):
            mol.triangles.append(sum((self._point(a) for a in args[:3]), ()) + mol.graphics_rgba())
        else:
            raise VMDError(f"'graphics {sub}' is not supported")
        return ""

    def _point(self, text: str) -> tuple[float, float, float]:
        values = [float(v) for v in self.split(text)]
        if len(values) != 3:
            raise VMDError(f"not a point: {text!r}")
        return tuple(values)

    @staticmethod
    def _options(args) -> dict:
        opts = {}
        for i, a in enumerate(args[:-1]):
            if a in ("radius", "resolution", "filled", "width", "style", "size", "thickness"):
                opts[a] = args[i + 1]
        return opts

    # atom selections
    def cmd_atomselect(self, ident, text, *args):
        if ident in ("macro", "delmacro", "list", "keywords", "functions"):
            raise VMDError(f"'atomselect {ident}' is not supported")
        mol = self.scene.molecule(ident)
        self._sel_count += 1
        name = f"atomselect{self._sel_count}"
        self._selections[name] = (mol, Selection(text))
        self._command(name, lambda *a, n=name: self._selection_cmd(n, *a))
        return name

    def _mask(self, mol: Molecule, sel: Selection) -> np.ndarray:
        if mol.atoms is None:
            raise VMDError(f"the atoms of molecule {mol.name!r} are not available")
        return sel.mask(mol.atoms)

    def _selection_cmd(self, name, sub, *args):
        mol, sel = self._selections[name]
        if sub == "delete":
            self._selections.pop(name, None)
            self.tcl.eval(f"interp alias vmd {name} {{}}")
            return ""
        if sub == "text":
            return sel.text
        if sub == "molid":
            return mol.id
        if sub in ("frame", "update", "global", "uplevel"):
            return ""
        mask = self._mask(mol, sel)
        if sub == "num":
            return int(mask.sum())
        if sub == "list":
            return tcl_list(np.nonzero(mask)[0])
        if sub == "get":
            keys = self.split(args[0])
            columns = [Selection._column(k, mol.atoms)[mask] for k in keys]
            rows = [c for c in columns] if len(keys) == 1 else list(zip(*columns))
            if len(keys) == 1:
                return tcl_list(_fmt(v) for v in rows[0])
            return tcl_list(tcl_list(_fmt(v) for v in r) for r in rows)
        if sub == "set":
            key = args[0]
            values = self.split(args[1])
            if key == "radius":
                mol.ops.append(("radius", sel.chimerax_target(), float(values[0])))
                return ""
            if key in ("beta", "occupancy"):
                getattr(mol.atoms, key)[mask] = float(values[0])
                return ""
            raise VMDError(f"'$sel set {key}' is not supported")
        if sub in ("moveby", "move"):
            if sub == "moveby":
                rotation, shift = np.eye(3), np.array([float(v) for v in self.split(args[0])])
            else:
                matrix = np.array([[float(v) for v in self.split(row)] for row in self.split(args[0])])
                rotation, shift = matrix[:3, :3], matrix[:3, 3]
            mol.atoms.coords[mask] = mol.atoms.coords[mask] @ rotation.T + shift
            mol.ops.append(("move", sel.chimerax_target(), rotation, shift))
            return ""
        if sub == "writepdb":
            path = args[0]
            origin = Origin(path=mol.origin.path if mol.origin else Path(path), parent=mol.origin,
                            parent_ops=list(mol.ops), spec=sel.chimerax_target())
            origin.atoms = mol.atoms.subset(mask)  # type: ignore[attr-defined]
            self.scene.virtual_files[path] = origin
            return ""
        raise VMDError(f"'$sel {sub}' is not supported")

    def cmd_measure(self, sub, *args):
        if sub == "center":
            mol, sel = self._selections[args[0]]
            mask = self._mask(mol, sel)
            if not mask.any():
                raise VMDError("measure center: empty selection")
            return tcl_list(_fmt(v) for v in mol.atoms.coords[mask].mean(axis=0))
        if sub == "fit":
            (m1, s1), (m2, s2) = self._selections[args[0]], self._selections[args[1]]
            a, b = m1.atoms.coords[self._mask(m1, s1)], m2.atoms.coords[self._mask(m2, s2)]
            if len(a) != len(b) or not len(a):
                raise VMDError("measure fit: selections of different sizes")
            matrix = _fit(a, b)
            return tcl_list(tcl_list(_fmt(v) for v in row) for row in matrix)
        if sub == "minmax":
            mol, sel = self._selections[args[0]]
            coords = mol.atoms.coords[self._mask(mol, sel)]
            return tcl_list([tcl_list(_fmt(v) for v in coords.min(axis=0)),
                             tcl_list(_fmt(v) for v in coords.max(axis=0))])
        if sub == "rmsd":
            (m1, s1), (m2, s2) = self._selections[args[0]], self._selections[args[1]]
            a, b = m1.atoms.coords[self._mask(m1, s1)], m2.atoms.coords[self._mask(m2, s2)]
            return _fmt(float(np.sqrt(((a - b) ** 2).sum(axis=1).mean())))
        raise VMDError(f"'measure {sub}' is not supported")

    # display
    def cmd_color(self, *args):
        sc = self.scene
        if len(args) >= 3 and args[0] == "Display" and args[1] == "Background":
            sc.background = color_rgb(args[2])
        elif len(args) >= 3 and args[0] == "scale" and args[1] == "method":
            sc.scale_method = args[2]
        elif len(args) >= 3 and args[0] == "Chain":
            sc.chain_colors[args[1]] = VMD_COLOR_NAMES.index(args[2]) if args[2] in VMD_COLOR_NAMES else int(args[2])
        elif len(args) >= 3 and args[0] == "Name":
            sc.name_colors[args[1]] = VMD_COLOR_NAMES.index(args[2]) if args[2] in VMD_COLOR_NAMES else int(args[2])
        return ""

    def cmd_display(self, sub, *args):
        if sub == "projection" and args:
            self.scene.projection = args[0].lower()
        elif sub == "depthcue" and args:
            self.scene.depthcue = args[0] in ("on", "1", "yes")
        return ""


def _fmt(v) -> str:
    if isinstance(v, (float, np.floating)):
        return "%.6g" % v
    return str(v)


def _fit(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """4x4 matrix moving the points a onto the points b (least squares, as VMD's measure fit)."""
    ca, cb = a.mean(axis=0), b.mean(axis=0)
    h = (a - ca).T @ (b - cb)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1, 1, d]) @ u.T
    matrix = np.eye(4)
    matrix[:3, :3] = rotation
    matrix[:3, 3] = cb - rotation @ ca
    return matrix


# --- ChimeraX script --------------------------------------------------------------------------

_RUNTIME = r'''from chimerax.core.commands import run as _sbl_run
import numpy as _sbl_np

_SBL_VMD_COLORS = %(colors)r
_SBL_CHAIN_COLORS = %(chain_colors)r
_SBL_NAME_COLORS = %(name_colors)r
_SBL_SCALE = %(scale)r


def _sbl_atoms(s, spec):
    """Atoms of structure s: an atom specification ('' all atoms, None no atom), a list of atoms
    [[chain, residue number, [atom names]], ...] or {keyword: value} (see Selection.chimerax_target)."""
    if spec is None:
        return s.atoms.filter(_sbl_np.zeros(len(s.atoms), bool))
    if spec == '':
        return s.atoms
    if isinstance(spec, dict):  # {keyword: value}: chain, resid, resname, name, element
        atoms = s.atoms
        mask = _sbl_np.ones(len(atoms), bool)
        for key, value in spec.items():
            column = {'chain': lambda: atoms.residues.chain_ids, 'resid': lambda: atoms.residues.numbers,
                      'resname': lambda: atoms.residues.names, 'name': lambda: atoms.names,
                      'element': lambda: atoms.element_names}[key]()
            mask &= column == (value.capitalize() if key == 'element' else value)
        return atoms.filter(mask)
    if isinstance(spec, list):
        keys = {(c, int(n), a) for c, n, names in spec for a in names}
        atoms = s.atoms
        residues = atoms.residues
        mask = _sbl_np.fromiter(((c, int(n), a) in keys for c, n, a in
                                 zip(residues.chain_ids, residues.numbers, atoms.names)), bool, len(atoms))
        return atoms.filter(mask)
    from chimerax.core.commands import AtomSpecArg
    text = '#%%s & ( %%s )' %% (s.id_string, spec)
    aspec, _, rest = AtomSpecArg.parse(text, session)
    if rest.strip():
        raise ValueError('ChimeraX could not read the atom specification %%r (stopped at %%r)' %% (text, rest))
    return aspec.evaluate(session).atoms


def _sbl_open(path, name):
    """Open a structure (other models of the file as coordinate sets), hidden, named as the VMD molecule."""
    models = _sbl_run(session, 'open "%%s" coordsets true' %% path, log=False) or []
    for m in models[1:]:
        session.models.close([m])
    s = models[0]
    s.name = name
    s.atoms.displays = False
    s.residues.ribbon_displays = False
    return s


def _sbl_move(s, spec, rotation, shift):
    atoms = _sbl_atoms(s, spec)
    atoms.coords = atoms.coords @ _sbl_np.array(rotation).T + _sbl_np.array(shift)


def _sbl_radius(s, spec, radius):
    _sbl_atoms(s, spec).radii = radius


def _sbl_colors(color, chain_ids, numbers, names, bfactors, scale):
    """RGBA (0-255) of atoms or residues for a VMD coloring method."""
    n = len(numbers)
    method = color[0].lower()
    if method == 'colorid':
        ids = [color[1]] * n
    elif method == 'chain':
        ids = [_SBL_CHAIN_COLORS.get(c, 0) for c in chain_ids]
    elif method in ('resid', 'residue'):
        ids = [int(r) %% len(_SBL_VMD_COLORS) for r in numbers]
    elif method == 'beta':
        low, high = scale if scale else (float(min(bfactors, default=0)), float(max(bfactors, default=1)))
        rgb = []
        for b in bfactors:
            t = 0.5 if high <= low else min(max((b - low) / (high - low), 0.0), 1.0)
            c0, c1 = (_SBL_SCALE[0], _SBL_SCALE[1]) if t < 0.5 else (_SBL_SCALE[1], _SBL_SCALE[2])
            u = 2 * t if t < 0.5 else 2 * t - 1
            rgb.append([a + (b2 - a) * u for a, b2 in zip(c0, c1)])
        return _sbl_np.array([[int(255 * v + 0.5) for v in c] + [255] for c in rgb], _sbl_np.uint8).reshape(-1, 4)
    else:  # Name, Element, Type and the other methods: by atom name
        ids = [_SBL_NAME_COLORS.get(nm[:1], 6) for nm in names]
    rgb = _sbl_np.array([_SBL_VMD_COLORS[i] for i in ids], float).reshape(-1, 3)
    out = _sbl_np.full((n, 4), 255, _sbl_np.uint8)
    out[:, :3] = (255 * rgb + 0.5).astype(_sbl_np.uint8)
    return out


def _sbl_rep(s, spec, style, color, opacity, scale=None):
    """A VMD representation: style ('cartoon', 'sphere', 'ball', 'stick', 'line', 'surface') and color of the atoms of spec."""
    from chimerax.atomic import Atom
    atoms = _sbl_atoms(s, spec)
    if len(atoms) == 0:
        return
    alpha = int(255 * opacity + 0.5)
    if style == 'cartoon':
        residues = atoms.unique_residues
        ca = [r.principal_atom or r.atoms[0] for r in residues]
        colors = _sbl_colors(color, residues.chain_ids, residues.numbers, [a.name for a in ca],
                             [a.bfactor for a in ca], scale)
        colors[:, 3] = alpha
        residues.ribbon_displays = True
        residues.ribbon_colors = colors
        return
    colors = _sbl_colors(color, atoms.residues.chain_ids, atoms.residues.numbers, atoms.names, atoms.bfactors, scale)
    colors[:, 3] = alpha
    atoms.colors = colors
    if style == 'surface':
        from chimerax.surface import surface
        for srf in surface(session, atoms):
            srf.color = tuple(int(v) for v in colors[0])
        return
    atoms.displays = True
    atoms.draw_modes = {'sphere': Atom.SPHERE_STYLE, 'ball': Atom.BALL_STYLE}.get(style, Atom.STICK_STYLE)
    if style == 'line':  # VMD Lines: thin sticks
        atoms.intra_bonds.radii = 0.05


def _sbl_group(name):
    from chimerax.core.models import Model
    g = Model(name, session)
    session.models.add([g])
    return g


def _sbl_surface(parent, name, va, na, ta, positions=None, colors=None, vertex_colors=None):
    from chimerax.core.models import Surface
    s = Surface(name, session)
    s.set_geometry(va, na, ta)
    if positions is not None:
        s.positions = positions
    if colors is not None:
        s.colors = colors
    if vertex_colors is not None:
        s.vertex_colors = vertex_colors
    session.models.add([s], parent=parent)
    return s


def _sbl_graphics(parent, npz_path, labels):
    """The graphics (cylinders, spheres, triangles of an .npz file) and texts ((text, xyz, rgb), ...)
    of a VMD molecule, as submodels; cylinders and spheres are drawn as instances of one shape."""
    if npz_path:
        from chimerax.geometry import Places, cylinder_rotations
        from chimerax.surface import cylinder_geometry, sphere_geometry2
        g = _sbl_np.load(npz_path)
        cyl = g['cylinders']
        if len(cyl):
            xyz0, xyz1 = cyl[:, 0:3].astype(_sbl_np.float32), cyl[:, 3:6].astype(_sbl_np.float32)
            p = _sbl_np.empty((len(cyl), 4, 4), _sbl_np.float32)
            cylinder_rotations(xyz0, xyz1, cyl[:, 6].astype(_sbl_np.float32), p)
            p[:, 3, :3] = 0.5 * (xyz0 + xyz1)
            va, na, ta = cylinder_geometry(nc=12, caps=False)
            _sbl_surface(parent, 'cylinders', va, na, ta, Places(opengl_array=p),
                         (255 * cyl[:, 7:11] + 0.5).astype(_sbl_np.uint8))
        sph = g['spheres']
        if len(sph):
            p = _sbl_np.zeros((len(sph), 4, 4), _sbl_np.float32)
            for i in range(3):
                p[:, i, i] = sph[:, 3]
            p[:, 3, :3] = sph[:, 0:3]
            p[:, 3, 3] = 1
            va, na, ta = sphere_geometry2(200)
            _sbl_surface(parent, 'spheres', va, na, ta, Places(opengl_array=p),
                         (255 * sph[:, 4:8] + 0.5).astype(_sbl_np.uint8))
        tri = g['triangles']
        if len(tri):
            va = tri[:, 0:9].reshape(-1, 3).astype(_sbl_np.float32)
            ta = _sbl_np.arange(len(va), dtype=_sbl_np.int32).reshape(-1, 3)
            v = va.reshape(-1, 3, 3)
            n = _sbl_np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
            n /= _sbl_np.maximum(_sbl_np.linalg.norm(n, axis=1), 1e-12)[:, None]
            na = _sbl_np.repeat(n, 3, axis=0).astype(_sbl_np.float32)
            vc = _sbl_np.repeat((255 * tri[:, 9:13] + 0.5).astype(_sbl_np.uint8), 3, axis=0)
            _sbl_surface(parent, 'triangles', va, na, ta, vertex_colors=vc)
    if labels:
        from chimerax.markers import MarkerSet
        from chimerax.label.label3d import label
        from chimerax.core.objects import Objects
        from chimerax.atomic import Atoms
        from chimerax.core.colors import Color
        ms = MarkerSet(session, 'labels')
        session.models.add([ms], parent=parent)
        for text, xyz, rgb in labels:
            m = ms.create_marker(xyz, (0, 0, 0, 255), 0.01)
            label(session, Objects(atoms=Atoms([m])), 'atoms', text=text, color=Color(list(rgb) + [1.0]))
'''


def _style_of(rep: Rep) -> str:
    word = rep.style.split()[0] if rep.style.split() else "Lines"
    style = STYLES.get(word.lower())
    if style is None:
        raise VMDError(f"the VMD representation {word!r} is not supported")
    return style


def _opacity(material: str) -> float:
    return VMD_TRANSPARENT_OPACITY if material.lower().startswith("transp") or material == "Glass" else 1.0


class ChimeraXWriter:
    def __init__(self, scene: Scene, out: Path, graphics_dir: Path, sources: list[str]) -> None:
        self.scene, self.out, self.graphics_dir, self.sources = scene, out, graphics_dir, sources

    def write(self) -> Path:
        sc = self.scene
        lines = [
            f"# ChimeraX script converted by the SBL from the VMD scripts {', '.join(self.sources)}\n",
            f"# (one ChimeraX model per VMD molecule). Open it in ChimeraX with: open {self.out.name}\n",
            _RUNTIME % {"colors": VMD_COLORS, "chain_colors": sc.chain_colors, "name_colors": sc.name_colors,
                        "scale": VMD_COLOR_SCALES.get(sc.scale_method, VMD_COLOR_SCALES["RWB"])},
            "\n",
        ]
        if self.graphics_dir.exists():
            for old in self.graphics_dir.glob("*.npz"):
                old.unlink()
        for k, mol in enumerate(sorted(sc.molecules.values(), key=lambda m: m.id), start=1):
            lines.extend(self._molecule(k, mol))
        commands = ["set bgColor rgb(%d,%d,%d)" % tuple(int(255 * v + 0.5) for v in sc.background),
                    "camera %s" % ("ortho" if sc.projection == "orthographic" else "mono"),
                    "lighting depthCue %s" % ("true" if sc.depthcue else "false"), "view"]
        lines.append("\n# Display (VMD: background, projection, depth cueing, view of all models)\n")
        lines.append(f"for _c in {commands!r}:\n"
                     "    try:\n"
                     "        _sbl_run(session, _c, log=False)\n"
                     "    except Exception as _e:  # e.g. without graphics (chimerax --nogui)\n"
                     "        print('SBL: %s: %s' % (_c, _e))\n")
        for w in sc.warnings:
            lines.append(f"# warning: {w}\n")
        self.out.write_text("".join(lines), encoding="utf-8")
        return self.out

    def _shows_atoms(self, mol: Molecule) -> bool:
        if mol.origin is None:
            return False
        for rep in mol.reps:
            if not rep.shown:
                continue
            try:
                sel = Selection(rep.selection)
            except VMDError:
                return True
            if mol.atoms is None:
                if sel.chimerax_spec() is not None:
                    return True
            elif sel.mask(mol.atoms).any():
                return True
        return False

    def _origin_call(self, origin: Origin, name: str) -> list[str]:
        """Code opening the atoms of an origin into the variable _s."""
        if origin.parent is None:
            return [f"_s = _sbl_open({str(origin.path)!r}, {name!r})\n"]
        lines = self._origin_call(origin.parent, name)
        lines.extend(self._ops(origin.parent_ops))
        lines.append(f"_keep = _sbl_atoms(_s, {origin.spec!r})\n")
        lines.append("_s.atoms.filter(~_sbl_np.isin(_sbl_np.arange(len(_s.atoms)), _s.atoms.indices(_keep))).delete()\n")
        return lines

    @staticmethod
    def _ops(ops) -> list[str]:
        out = []
        for op in ops:
            if op[0] == "move":
                out.append(f"_sbl_move(_s, {op[1]!r}, {np.round(op[2], 8).tolist()!r}, {np.round(op[3], 6).tolist()!r})\n")
            elif op[0] == "radius":
                out.append(f"_sbl_radius(_s, {op[1]!r}, {op[2]!r})\n")
        return out

    def _molecule(self, k: int, mol: Molecule) -> list[str]:
        lines = [f"\n# VMD molecule {mol.id}: {mol.name}\n"]
        if self._shows_atoms(mol):
            lines.extend(self._origin_call(mol.origin, mol.name))
            lines.extend(self._ops(mol.ops))
            for rep in mol.reps:
                if not rep.shown:
                    continue
                try:
                    spec = Selection(rep.selection).chimerax_target()
                    style = _style_of(rep)
                except VMDError as e:
                    lines.append(f"# representation not converted: {e}\n")
                    continue
                if spec is None:
                    continue
                lines.append(f"_sbl_rep(_s, {spec!r}, {style!r}, {rep.color!r}, {_opacity(rep.material)!r}, "
                             f"{rep.scale!r})\n")
        else:
            lines.append(f"_s = _sbl_group({mol.name!r})\n")
        graphics = None
        if mol.has_graphics():
            self.graphics_dir.mkdir(parents=True, exist_ok=True)
            safe = re.sub(r"[^A-Za-z0-9_.-]", "_", mol.name)[:60]
            graphics = self.graphics_dir / f"{k}_{safe}.npz"
            np.savez_compressed(graphics,
                                cylinders=np.array(mol.cylinders, float).reshape(-1, 11),
                                spheres=np.array(mol.spheres, float).reshape(-1, 8),
                                triangles=np.array(mol.triangles, float).reshape(-1, 13))
        if graphics or mol.labels:
            labels = [(t, tuple(round(v, 4) for v in xyz), tuple(rgb)) for t, xyz, rgb in mol.labels]
            lines.append(f"_sbl_graphics(_s, {str(graphics) if graphics else None!r}, {labels!r})\n")
        if not mol.visible:
            lines.append("_s.display = False\n")
        return lines


def vmd_scripts(post_dir: Path) -> list[Path]:
    """The VMD scripts of a directory, in the order the VMD plugins source them (lsort -dictionary)."""
    def key(p: Path):
        return [(int(t), "") if t.isdigit() else (0, t.lower()) for t in re.split(r"(\d+)", p.name)]
    return sorted(Path(post_dir).glob("*.vmd"), key=key)


def convert(vmd_files: list[Path], out: Path, graphics_dir: Path | None = None) -> tuple[Path, list[str]]:
    """Run the VMD scripts and write the ChimeraX script; returns its path and the conversion warnings."""
    scene = Scene()
    interp = VMDInterpreter(scene)
    interp.sourced_by_plugin = {Path(p).resolve() for p in vmd_files}
    for path in vmd_files:
        interp.source(Path(path))
    graphics_dir = graphics_dir or out.with_name(out.stem + "_graphics")
    ChimeraXWriter(scene, out, graphics_dir, [Path(p).name for p in vmd_files]).write()
    return out, scene.warnings


def convert_post_dir(post_dir: Path, name: str = "1_chimerax.py") -> Path | None:
    """Convert the VMD scripts of post_dir into post_dir/<name>; None if there is no VMD script."""
    post_dir = Path(post_dir)
    files = vmd_scripts(post_dir)
    if not files:
        return None
    out, warnings = convert(files, post_dir / name)
    for w in warnings:
        print(f"VMD to ChimeraX: {w}")
    return out


def main(argv: list[str] | None = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(description="Convert the VMD scripts (*.vmd) of a directory into a ChimeraX script.")
    parser.add_argument("post_dir", help="Directory with the VMD scripts (e.g. the post directory of a plugin run)")
    parser.add_argument("-o", "--output", default="1_chimerax.py", help="Name of the ChimeraX script (default: 1_chimerax.py)")
    args = parser.parse_args(argv)
    out = convert_post_dir(Path(args.post_dir), args.output)
    if out is None:
        print(f"No VMD script in {args.post_dir}")
        return 1
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
