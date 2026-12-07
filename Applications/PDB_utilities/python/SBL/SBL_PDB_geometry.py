class InternalCoordsGeometry:
    def __init__(self):
        pass


    def _safe_norm(v):
        n = np.linalg.norm(v)
        if n < 1e-12:
            return np.zeros_like(v), 0.0
        return v / n, n


    # Internal-coordinate placement for exact bond length + angle + dihedral
    def place_atom_internal(A, B, C, bond_length, bond_angle_deg, dihedral_deg):
        """
        Place atom D attached to C given reference atoms A-B-C and desired:
          - |D - C| = bond_length
          - angle B-C-D = bond_angle_deg (degrees)
          - dihedral A-B-C-D = dihedral_deg (degrees)
        Implementation uses the standard orthonormal basis at C:
          u = normalize(B - C)       (points from C toward B)
          v = normalized component of (A - B) perpendicular to u
          w = u x v
        Then D = C + r * (cos(theta)*u + sin(theta)*(cos(phi)*v + sin(phi)*w))
        NOTE: this is the corrected sign convention (u points C->B).
        """
        A = np.asarray(A); B = np.asarray(B); C = np.asarray(C)
        bond_angle = math.radians(bond_angle_deg)
        dihedral = math.radians(dihedral_deg)
    
        # u: unit vector from C to B (C->B)
        u, nu = _safe_norm(B - C)
        if nu < 1e-12:
            raise ValueError("B and C are coincident or too close")
    
        # v: projection of (A - B) orthogonal to u
        v_raw = A - B
        v_perp = v_raw - np.dot(v_raw, u) * u
        nv = np.linalg.norm(v_perp)
        if nv < 1e-12:
            # degenerate: choose an arbitrary perpendicular to u
            if abs(u[0]) < 0.9:
                tmp = np.array([1.0, 0.0, 0.0])
            else:
                tmp = np.array([0.0, 1.0, 0.0])
            v_perp = tmp - np.dot(tmp, u) * u
            nv = np.linalg.norm(v_perp)
        v = v_perp / (nv + 1e-12)
    
        # w: orthonormal third axis
        w = np.cross(u, v)
    
        # coordinates in local basis (attached to C)
        x = math.cos(bond_angle)
        y = math.sin(bond_angle) * math.cos(dihedral)
        z = math.sin(bond_angle) * math.sin(dihedral)
    
        # combine and scale by bond length
        D = C + bond_length * (x * u + y * v + z * w)
        return D


class BackboneResidue(InternalCoordsGeometry):
    def __init__(self, residue, prev_residue=None):
        self.residue = residue
        self.chain_id = residue.get_parent().id
        self.resseq = residue.id
        self.atoms = self._extract_atoms(residue)
        self.H = self._get_or_estimate_H(prev_residue)

        self.NH_BOND_LEN =
        self.NH_ANGLE_DEG =  

    def _extract_atoms(self, res):
    """
    Return dict with coordinates for N, CA, C, O, H (if present) for a residue.
    H may be missing. C_prev required to estimate H.
    """     
    atoms = {} 
    for name in ("N", "CA", "C", "O", "H"):
        if name in res:
            atoms[name] = res[name].coord.copy()
        else:
            atoms[name] = None
    return atoms


    def place_amide_H_bisector(N, CA, C_prev, bond_length=NH_BOND_LEN):
        """
        Place backbone amide hydrogen H at residue N using bisector of vectors to C_prev and CA.
        N, CA, C_prev: numpy arrays (3,)
        Returns H coordinate (3,)
        Notes:
          - Requires C_prev and CA present. If C_prev is None, will fall back to placing H
            in direction opposite to C=O (not ideal).
          - Produces H lying in peptide plane, approximately satisfying H-N-CA ≈ 120°.
        """
        if N is None:
            raise ValueError("N coordinate required")
        if CA is None and C_prev is None:
            raise ValueError("At least one of CA or C_prev coordinates must be provided")
    
        # Vectors from N toward neighbors
        v_ca, na = _safe_norm(np.asarray(CA) - np.asarray(N)) if CA is not None else (None, 0.0)
        v_cprev, nc = _safe_norm(np.asarray(C_prev) - np.asarray(N)) if C_prev is not None else (None, 0.0)
    
        if v_ca is None:
            # fallback: point roughly along C_prev->N direction (reverse)
            # H roughly points away from C_prev: so use -normalize(C_prev-N)
            v = -v_cprev
        elif v_cprev is None:
            # fallback: point roughly along -CA (away from CA)
            v = -v_ca
        else:
            # bisector of v_ca and v_cprev
            # H should lie roughly between the two bonds, so take normalized (v_ca + v_cprev)
            sum_vec = (v_ca + v_cprev)
            s_norm = np.linalg.norm(sum_vec)
            if s_norm < 1e-6:
                # nearly collinear opposite vectors (rare): pick vector perpendicular in peptide plane
                # use cross product to get plane normal and rotate slightly
                plane_norm = np.cross(v_cprev, v_ca)
                if np.linalg.norm(plane_norm) < 1e-6:
                    # degenerate: fall back to -v_ca
                    v = -v_ca
                else:
                    # choose vector in plane roughly bisecting
                    v = (v_ca - v_cprev)  # arbitrary fallback
                    v = v / (np.linalg.norm(v) + 1e-12)
            else:
                v = sum_vec / s_norm
            # H direction should point *away* from peptide backbone; ensure pointing outward
            # We want H such that angle H-N-CA is ~120°, check sign:
            # If dot(v, v_ca) > 0.5 (i.e. too aligned with CA), invert
            if np.dot(v, v_ca) > 0.9:
                v = -v
    
        H = np.asarray(N) + (v / (np.linalg.norm(v) + 1e-12)) * bond_length
        return H
    
    
    def place_amide_H_internal(N, CA, C_prev, bond_length=NH_BOND_LEN, bond_angle_deg=NH_ANGLE_DEG):
        """
        Place H using internal coordinates anchored on (C_prev - N - CA).
        We'll choose dihedral so H lies in the peptide plane: dihedral = 0 or 180 deg.
        Use 180 deg so H and C_prev are roughly trans across the peptide.
        """
        # Use A = C_prev, B = N, C = CA; want to place H as D
        if C_prev is None or CA is None:
            # fallback to bisector method
            return place_amide_H_bisector(N, CA, C_prev, bond_length=bond_length)
    
        # set dihedral so H is in peptide plane; choose 180 to put H opposite side
        dihedral_deg = 180.0
    
        # Use references A' = C_prev, B' = CA, C' = N and place D attached to N (C').
        A_ref = C_prev
        B_ref = CA
        C_ref = N
    
        # Now bond angle at C' is angle B'-C'-D = CA - N - H
        # dihedral choose 0 (in plane); pick sign so H points outward; use 180 or 0 as needed
        D = place_atom_internal(A_ref, B_ref, C_ref, bond_length, bond_angle_deg, dihedral_deg)
        return D

