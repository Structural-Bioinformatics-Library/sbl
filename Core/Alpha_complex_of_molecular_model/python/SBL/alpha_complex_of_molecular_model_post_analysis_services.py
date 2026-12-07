from __future__ import annotations
import json
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union


class THREEJSBuilder:
    """Generate Three.js viewer input 1.json file for Panel web application."""
    def __init__(self, output_dir: Path, post_dir: Path, type: Optional[Union[int, List[int]]] = 1) -> None:
        self.output_dir = output_dir
        self.post_dir = post_dir
        self.type = type
        # lazy caches
        self._vertex_classes: Dict[int, str] = {}
        self._coords: Dict[int, Tuple[float, float, float]] = {}
        self._selected_ids: List[int] = []
        self._id_map: Dict[int, int] = {}
        self._edges_idx: List[int] = []
        self._tris_idx: List[int] = []
        self._tets_idx: List[int] = []

    def create(self) -> None:
        """Create Three.js viewer input JSON file 1.json.

        Args:
            output_dir: Directory where SBL exe output files are located.
            post_dir: Directory to store post-analysis outputs.
        """
        # Ensure output directory exists
        self.post_dir.mkdir(parents=True, exist_ok=True)

        structure_data = self._extract_structure_data()

        # Write to JSON file
        json_file = self.post_dir / "1.json"
        with json_file.open("w", encoding="utf-8") as json_file:
            json.dump(structure_data, json_file, indent=4)

    def _extract_structure_data(self) -> Dict:
        """Extract structure data from output files for Three.js viewer.

        Args:
            output_dir: Directory where SBL exe output files are located.
        Returns:
            A dictionary representing the structure data for Three.js viewer.
        """
        # Load raw inputs
        self._read_vertex_classification()
        self._read_atomic_coordinates()

        # Select vertices and build ID remapping first (needed by edges/triangles/tets)
        self._extract_vertex()
        self._extract_edges()
        self._extract_triangles()
        self._extract_cells()

        atomic_coordinates = self._extract_atomic_coordinates()
        structure_data = self._assemble_structure_data(
            atomic_coordinates=atomic_coordinates,
        )
        return structure_data

    # -------------------- File discovery helpers --------------------
    def _glob_one(self, pattern: str) -> Optional[Path]:
        matches = list(self.output_dir.glob(pattern))
        return matches[0] if matches else None

    def _read_lines(self, path: Path) -> List[str]:
        with path.open('r', encoding='utf-8') as f:
            return [ln.strip() for ln in f if ln.strip() and not ln.lstrip().startswith('#')]

    # -------------------- Raw readers --------------------
    def _read_vertex_classification(self) -> None:
        if self._vertex_classes:
            return
        path = self._glob_one('*-alpha-complex-vertex-classification.txt')
        if not path:
            warnings.warn('Vertex classification file not found. Will include all vertices from xyz.')
            self._vertex_classes = {}
            return
        classes: Dict[int, str] = {}
        for ln in self._read_lines(path):
            parts = ln.split()
            if len(parts) < 2:
                continue
            try:
                vid = int(parts[0])
            except ValueError:
                continue
            cls = parts[-1].upper()
            classes[vid] = cls
        self._vertex_classes = classes

    def _read_atomic_coordinates(self) -> None:
        if self._coords:
            return
        path = self._glob_one('*-xyz.txt')
        if not path:
            warnings.warn('XYZ coordinates file not found; viewer will be empty.')
            self._coords = {}
            return
        coords: Dict[int, Tuple[float, float, float]] = {}
        for ln in self._read_lines(path):
            parts = ln.split()
            if len(parts) < 4:
                continue
            try:
                vid = int(parts[0])
                x, y, z = float(parts[1]), float(parts[2]), float(parts[3])
            except ValueError:
                continue
            coords[vid] = (x, y, z)
        self._coords = coords

    # -------------------- Extractors building remapped data --------------------
    def _selected_class_labels(self) -> Optional[List[str]]:
        """Return the class labels to include based on self.type.

        0 -> SINGULAR, 1 -> REGULAR, 2 -> INTERIOR. None => include all non-EXTERIOR.
        """
        if self.type is None:
            return None  # treated as include all (except EXTERIOR when present)
        mapping = {0: 'SINGULAR', 1: 'REGULAR', 2: 'INTERIOR'}
        if isinstance(self.type, list):
            labels = [mapping.get(t, 'REGULAR') for t in self.type]
        else:
            labels = [mapping.get(self.type, 'REGULAR')]
        # unique, uppercase
        out: List[str] = []
        for lb in (lb.upper() for lb in labels):
            if lb not in out:
                out.append(lb)
        return out

    def _extract_vertex(self) -> None:
        """Compute selected vertex IDs and the remapping id->index used in geometry arrays."""
        selected_labels = self._selected_class_labels()

        # If we have classification info, filter by selected labels; otherwise include all coords
        if self._vertex_classes:
            if selected_labels is None:
                # include all that are not EXTERIOR
                vids = [vid for vid, cls in self._vertex_classes.items() if cls != 'EXTERIOR']
            else:
                labels = set(lbl.upper() for lbl in selected_labels)
                vids = [vid for vid, cls in self._vertex_classes.items() if cls in labels]
        else:
            vids = list(self._coords.keys())

        # Only keep vertices with coordinates
        vids = [vid for vid in vids if vid in self._coords]
        vids.sort()
        self._selected_ids = vids
        self._id_map = {vid: i for i, vid in enumerate(self._selected_ids)}

    def _edge_tri_label_filter(self, label: str) -> bool:
        sel = self._selected_class_labels()
        if sel is None:
            # include all but EXTERIOR when classification present
            return label != 'EXTERIOR'
        return label in set(s.upper() for s in sel)

    def _extract_edges(self) -> None:
        path = self._glob_one('*-alpha-complex-edges.txt')
        self._edges_idx = []
        if not path:
            return
        for ln in self._read_lines(path):
            parts = ln.split()
            if len(parts) < 3:
                continue
            try:
                a, b = int(parts[0]), int(parts[1])
            except ValueError:
                continue
            label = parts[-1].upper()
            if not self._edge_tri_label_filter(label):
                continue
            if a in self._id_map and b in self._id_map:
                self._edges_idx.extend([self._id_map[a], self._id_map[b]])

    def _extract_triangles(self) -> None:
        path = self._glob_one('*-alpha-complex-triangles.txt')
        self._tris_idx = []
        if not path:
            return
        for ln in self._read_lines(path):
            parts = ln.split()
            if len(parts) < 4:
                continue
            try:
                a, b, c = int(parts[0]), int(parts[1]), int(parts[2])
            except ValueError:
                continue
            label = parts[-1].upper()
            if not self._edge_tri_label_filter(label):
                continue
            if a in self._id_map and b in self._id_map and c in self._id_map:
                self._tris_idx.extend([self._id_map[a], self._id_map[b], self._id_map[c]])

    def _extract_cells(self) -> None:
        path = self._glob_one('*-alpha-complex-cells.txt')
        self._tets_idx = []
        if not path:
            return
        for ln in self._read_lines(path):
            parts = ln.split()
            if len(parts) < 5:
                continue
            try:
                a, b, c, d = int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3])
            except ValueError:
                continue
            label = parts[-1].upper()
            if not self._edge_tri_label_filter(label):
                continue
            if all(v in self._id_map for v in (a, b, c, d)):
                self._tets_idx.extend([
                    self._id_map[a], self._id_map[b], self._id_map[c], self._id_map[d]
                ])

    def _extract_atomic_coordinates(self) -> List[float]:
        # positions flattened in the order of selected IDs
        positions: List[float] = []
        for vid in self._selected_ids:
            x, y, z = self._coords[vid]
            positions.extend([x, y, z])
        return positions

    # -------------------- Assembly --------------------
    def _assemble_structure_data(self, *, atomic_coordinates: List[float]) -> Dict:
        # Materials: choose a default color based on classification type for clarity
        type_colors = {
            0: '#e74c3c',  # SINGULAR -> red
            1: '#2ecc71',  # REGULAR  -> green
            2: '#3498db',  # INTERIOR -> blue
        }
        # If a single type is selected, honor its color; for multiple, use a neutral default
        if isinstance(self.type, list):
            default_color = type_colors.get(self.type[0], '#4DA3FF') if len(self.type) == 1 else '#4DA3FF'
        else:
            default_color = type_colors.get(self.type, '#4DA3FF')

        materials = {
            'default': { 'color': default_color, 'opacity': 0.9 },
            'wire':    { 'color': '#FF7F50', 'opacity': 1.0 }
        }

        # Compute camera from positions (simple centroid + bbox heuristic)
        camera = {
            'position': [10, 10, 10],
            'target': [0, 0, 0],
            'fov': 50
        }
        if atomic_coordinates:
            pts = [(atomic_coordinates[i], atomic_coordinates[i+1], atomic_coordinates[i+2])
                   for i in range(0, len(atomic_coordinates), 3)]
            minx = min(p[0] for p in pts); maxx = max(p[0] for p in pts)
            miny = min(p[1] for p in pts); maxy = max(p[1] for p in pts)
            minz = min(p[2] for p in pts); maxz = max(p[2] for p in pts)
            cx = 0.5 * (minx + maxx); cy = 0.5 * (miny + maxy); cz = 0.5 * (minz + maxz)
            dx = maxx - minx; dy = maxy - miny; dz = maxz - minz
            radius = max(dx, dy, dz) * 0.5
            dist = max(1.0, radius * 2.5)
            camera['target'] = [cx, cy, cz]
            camera['position'] = [cx + dist, cy + dist, cz + dist]

        scene: Dict[str, object] = {
            'background': '#f5f5f5',
            'materials': materials,
            'axes': { 'enabled': True, 'size': 2 },
            'grid': { 'enabled': False },
            'nodes': {
                'positions': atomic_coordinates,
                'radius': 0.3,
                'material': 'default'
            },
            'camera': camera,
            # optional transforms placeholder
            'transforms': {}
        }

        if self._edges_idx:
            scene['edges'] = { 'indices': self._edges_idx, 'material': 'wire' }
        if self._tris_idx:
            scene['triangles'] = { 'indices': self._tris_idx, 'material': 'default' }
        if self._tets_idx:
            scene['tets'] = { 'indices': self._tets_idx }

        return {
            'viewer': 'threejs-geom',
            'schema': 'sbl-threejs-geom@1',
            'scene': scene
        }
    

class SummaryWriter:
    """Write summary text output for Alpha Complex of Molecular Model plugin."""
    def write(self, output_dir: Path, post_dir: Path, type: Optional[Union[int, List[int]]] = 1) -> None:
        """Write summary text output file outputText1.txt.

        Args:
            output_dir: Directory where SBL exe output files are located.
            post_dir: Directory to store post-analysis outputs.
        """
        summary_file = post_dir / "outputText1.txt"
        with summary_file.open("w", encoding="utf-8") as f:
            if type is None:
                f.write("No specific type selected for visualization.\n")
            else:
                mapping = {0: 'SINGULAR', 1: 'REGULAR', 2: 'INTERIOR'}
                if isinstance(type, list):
                    names = [mapping.get(t, 'REGULAR') for t in type]
                else:
                    names = [mapping.get(type, 'REGULAR')]
                uniq = []
                for n in names:
                    if n not in uniq:
                        uniq.append(n)
                f.write(f"Selected types for visualization: {', '.join(uniq)}\n")
            f.write("\nPost-analysis completed successfully.\n")