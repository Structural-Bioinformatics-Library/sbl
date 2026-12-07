"""VMD -> ChimeraX conversion of the post-analysis scripts (Core/Molecular_viewers/python/SBL/vmd_to_chimerax.py).

The ChimeraX plugins show the scene of the VMD scripts: these tests run small VMD scripts
through the converter and check the recorded scene and the written ChimeraX script. The
generated scripts are run in ChimeraX itself by the manual checks of the plugins.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

SBL_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(SBL_ROOT / "Core" / "Molecular_viewers" / "python" / "SBL"))

v = pytest.importorskip("vmd_to_chimerax")

PDB = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 95.00           N
ATOM      2  CA  ALA A   1       1.000   0.000   0.000  1.00 95.00           C
ATOM      3  C   ALA A   1       2.000   0.000   0.000  1.00 95.00           C
ATOM      4  O   ALA A   1       3.000   0.000   0.000  1.00 95.00           O
ATOM      5  CB  ALA A   1       1.000   1.000   0.000  1.00 95.00           C
ATOM      6  N   GLY B   2      10.000   0.000   0.000  1.00 40.00           N
ATOM      7  CA  GLY B   2      11.000   0.000   0.000  1.00 40.00           C
ATOM      8  C   GLY B   2      12.000   0.000   0.000  1.00 40.00           C
ATOM      9  O   GLY B   2      13.000   0.000   0.000  1.00 40.00           O
HETATM   10  O   HOH B   3      20.000   0.000   0.000  1.00 10.00           O
END
"""


@pytest.fixture
def post(tmp_path: Path) -> Path:
    (tmp_path / "s.pdb").write_text(PDB)
    return tmp_path


def _scene(post: Path, script: str) -> v.Scene:
    (post / "1.vmd").write_text(script)
    scene = v.Scene()
    interp = v.VMDInterpreter(scene)
    for f in v.vmd_scripts(post):
        interp.source(f)
    return scene


# --- selections ---------------------------------------------------------------------------------

@pytest.mark.parametrize("text, expected", [
    ("all", 10), ("none", 0), ("protein", 9), ("water", 1), ("backbone", 8),
    ("chain A", 5), ("chain A B", 10), ("resid 2 to 3", 5), ("resname GLY HOH", 5),
    ("name CA CB", 3), ("element C", 5), ("beta >= 90", 5), ("beta < 50 and not water", 4),
    ("protein and (chain B or name CB)", 5), ("(chain A and resid 1 and name CB) or (chain B and resid 2 and name CA)", 2),
])
def test_selection_evaluation(post: Path, text: str, expected: int) -> None:
    atoms = v.read_pdb(post / "s.pdb")
    assert int(v.Selection(text).mask(atoms).sum()) == expected


@pytest.mark.parametrize("text, spec", [
    ("all", ""), ("none", None), ("chain A B", "/A,B"), ("resid 1 2 3 7", ":1-3,7"),
    ("name CA CB", "@CA,CB"), ("protein and beta >= 90", "( protein ) & ( @@bfactor>=90 )"),
    ("not water", "~( solvent )"), ("all and chain A", "/A"), ("none or chain A", "/A"),
])
def test_selection_chimerax_spec(text: str, spec) -> None:
    """Parenthesized attribute tests need spaces: ChimeraX reads '(@@bfactor>=90)' as the value '90)'."""
    assert v.Selection(text).chimerax_spec() == spec


def test_selection_targets_for_atom_lists_and_simple_selections() -> None:
    listed = " or ".join(f"(chain A and resid {r} and name {n})" for r, n in ((1, "CA"), (1, "CB"), (2, "N"), (3, "O")))
    assert v.Selection(listed).chimerax_target() == [["A", 1, ["CA", "CB"]], ["A", 2, ["N"]], ["A", 3, ["O"]]]
    assert v.Selection(" element C and name CB").chimerax_target() == {"element": "C", "name": "CB"}
    assert v.Selection("chain A or chain B").chimerax_target() == "( /A ) | ( /B )"


def test_unsupported_selection_is_an_error() -> None:
    with pytest.raises(v.VMDError):
        v.Selection("within 5 of chain A")


# --- scene recording ------------------------------------------------------------------------------

def test_molecules_representations_and_visibility(post: Path) -> None:
    scene = _scene(post, """
mol new s.pdb
mol modselect 0 top protein
mol modstyle 0 top NewCartoon 0.3 10.0 4.1 0
mol modcolor 0 top Chain
mol modmaterial 0 top Transparent
mol off top
lassign [molinfo top get filename] fname
mol new $fname
mol rename top {chain_A}
mol modselect 0 top "chain A"
mol modcolor 0 top "ColorID 1"
mol representation VDW 1.0 12.0
mol selection {name CA}
mol addrep top
""")
    first, second = scene.molecules[0], scene.molecules[1]
    assert (first.name, first.visible) == ("s.pdb", False)
    assert (first.reps[0].style.split()[0], first.reps[0].selection, first.reps[0].color, first.reps[0].material) == \
        ("NewCartoon", "protein", ("Chain",), "Transparent")
    assert second.name == "chain_A" and second.visible
    assert [(r.selection, r.color) for r in second.reps] == [("chain A", ("ColorID", 1)), ("name CA", ("Name",))]
    assert second.origin.path == (post / "s.pdb").resolve()


def test_graphics_labels_and_display(post: Path) -> None:
    scene = _scene(post, """
color Display Background white
display projection orthographic
mol new s.pdb
mol modselect 0 top none
graphics top color red
graphics top cylinder {0 0 0} {1 0 0} radius 0.05
graphics top material Transparent
graphics top sphere {1 1 1} radius 2
draw text {0 1 0} "A"
graphics top triangle {0 0 0} {1 0 0} {0 1 0}
""")
    mol = scene.molecules[0]
    assert mol.cylinders == [(0, 0, 0, 1, 0, 0, 0.05, 1, 0, 0, 1.0)]
    assert mol.spheres == [(1, 1, 1, 2, 1, 0, 0, v.VMD_TRANSPARENT_OPACITY)]
    assert mol.labels == [("A", (0, 1, 0), (1, 0, 0))]
    assert len(mol.triangles) == 1
    assert scene.background == (1, 1, 1) and scene.projection == "orthographic"


def test_moves_measure_and_writepdb_subsets(post: Path) -> None:
    scene = _scene(post, """
mol new s.pdb
set sel [atomselect top "chain A"]
set c [measure center $sel]
$sel moveby [list [expr {-[lindex $c 0]}] 0 0]
set n [$sel num]
$sel writepdb tmp_a.pdb
$sel delete
set m [mol new tmp_a.pdb]
if {[file exists tmp_a.pdb]} { file delete tmp_a.pdb }
mol rename $m "sub_$n"
""")
    mol, sub = scene.molecules[0], scene.molecules[1]
    assert np.allclose(mol.atoms.coords[:5].mean(axis=0), [0, 0.2, 0])
    assert mol.ops[0][0] == "move" and np.allclose(mol.ops[0][3], [-1.4, 0, 0])
    assert sub.name == "sub_5" and len(sub.atoms) == 5
    assert sub.origin.parent is mol.origin and sub.origin.spec == {"chain": "A"}


def test_measure_fit_superimposes(post: Path) -> None:
    scene = _scene(post, """
mol new s.pdb
mol new s.pdb
set all [atomselect 1 all]
$all moveby {5 -3 2}
set a [atomselect 1 "name CA"]
set b [atomselect 0 "name CA"]
$all move [measure fit $a $b]
""")
    assert np.allclose(scene.molecules[1].atoms.coords, scene.molecules[0].atoms.coords, atol=1e-6)


def test_script_runs_tcl_and_reads_files_read_only(post: Path) -> None:
    (post / "residues.txt").write_text("1\n2\n")
    scene = _scene(post, """
proc read_list {f} { set fp [open $f r]; set out {}; while {[gets $fp line] >= 0} { lappend out $line }; close $fp; return $out }
set post_dir [file dirname [info script]]
foreach f [glob -nocomplain [file join $post_dir residues*.txt]] {
    mol new s.pdb
    mol rename top "res_[join [read_list $f] _]"
}
""")
    assert [m.name for m in scene.molecules.values()] == ["res_1_2"]


def test_unsafe_commands_are_not_available(post: Path) -> None:
    scene = _scene(post, "mol new s.pdb\nexec touch hacked\n")
    assert not (post / "hacked").exists()
    assert any("exec" in w for w in scene.warnings)
    scene = _scene(post, "set fp [open written.txt w]\n")
    assert not (post / "written.txt").exists()
    assert any("read-only" in w for w in scene.warnings)


def test_errors_are_reported_with_the_vmd_line(post: Path) -> None:
    scene = _scene(post, "mol new s.pdb\nmol modstyle 0 7 VDW\n")
    assert len(scene.molecules) == 1
    assert any("no molecule '7'" in w and "mol modstyle" in w for w in scene.warnings)


def test_vmd_scripts_are_sourced_in_dictionary_order(tmp_path: Path) -> None:
    for name in ("10.vmd", "2.vmd", "1.vmd", "b.vmd", "notes.txt"):
        (tmp_path / name).write_text("")
    assert [p.name for p in v.vmd_scripts(tmp_path)] == ["1.vmd", "2.vmd", "10.vmd", "b.vmd"]


# --- ChimeraX script ---------------------------------------------------------------------------

def test_chimerax_script(post: Path) -> None:
    (post / "1.vmd").write_text("""
mol new s.pdb
mol modselect 0 top protein
mol modstyle 0 top NewCartoon
mol off top
mol new s.pdb
mol rename top {graph}
mol modselect 0 top none
graphics top cylinder {0 0 0} {1 0 0} radius 0.1
draw text {0 0 0} "A"
""")
    out = v.convert_post_dir(post)
    text = out.read_text()
    compile(text, str(out), "exec")
    assert out == post / "1_chimerax.py"
    first, second = text.index("# VMD molecule 0: s.pdb"), text.index("# VMD molecule 1: graph")
    assert "_sbl_open(" in text[first:second] and "_sbl_rep(_s, 'protein', 'cartoon'" in text[first:second]
    assert "_s.display = False" in text[first:second]
    assert "_sbl_group('graph')" in text[second:] and "_sbl_open(" not in text[second:]
    graphics = np.load(post / "1_chimerax_graphics" / "2_graph.npz")
    assert graphics["cylinders"].shape == (1, 11) and graphics["triangles"].shape == (0, 13)
    assert v.convert_post_dir(post / "1_chimerax_graphics") is None  # no VMD script there


def test_scripts_sourced_by_the_plugin_are_sourced_once(post: Path) -> None:
    """post/1.vmd may source another post/*.vmd for a standalone use: the plugins source both anyway."""
    (post / "1.vmd").write_text("mol new s.pdb\nif {[file exists {vmd-k2.vmd}]} { source {vmd-k2.vmd} }\n")
    (post / "vmd-k2.vmd").write_text("mol new s.pdb\nmol rename top domains\n")
    (post / "extra.tcl").write_text("mol new s.pdb\nmol rename top extra\n")
    (post / "2.vmd").write_text("source extra.tcl\n")
    out, warnings = v.convert(v.vmd_scripts(post), post / "1_chimerax.py")
    names = [line.split(": ", 1)[1] for line in out.read_text().splitlines() if line.startswith("# VMD molecule")]
    assert names == ["s.pdb", "extra", "domains"] and not warnings
