"""CD3-VHH P12 hotspot resampling transform.

Keeps the two fixed target hotspots on CD3 epsilon chain E:
  E56 GLU OE2 and E79 GLU OE1
and resamples the third hotspot (P3) from exposed atoms in the E100-105
PRGSKP loop.  The sampled P3 atom is written into the C_HOT annotation and,
when ``CD3_HOTSPOT_AUDIT`` is set, appended as one JSON line to that file.
"""

from __future__ import annotations

import json
import os
from typing import Any

import numpy as np
from atomworks.ml.transforms.base import Transform
from biotite.structure import sasa

from rfproteina.conditions import C_HOT

_FIXED_HOTSPOTS = (
    ("E", 56, "GLU", "OE2"),
    ("E", 79, "GLU", "OE1"),
)
_P3_CHAIN = "E"
_P3_AUTH_IDS = (100, 101, 102, 103, 104, 105)
_P3_RESIDUES = ("PRO", "ARG", "GLY", "SER", "LYS", "PRO")


class ResampleP3Hotspot(Transform):
    """Resample the P3 hotspot from CD3 epsilon E100-105 (PRGSKP)."""

    def __init__(
        self,
        min_atom_sasa: float = 1.0,
        min_distance: float = 5.0,
        probe_radius: float = 1.4,
    ) -> None:
        self.min_atom_sasa = float(min_atom_sasa)
        self.min_distance = float(min_distance)
        self.probe_radius = float(probe_radius)

    @staticmethod
    def _auth_ids(atom_array: Any) -> np.ndarray:
        """Return auth residue IDs as strings (matches preflight_inputs.py)."""
        return np.asarray(atom_array.auth_seq_id).astype(str)

    @staticmethod
    def _auth_ids_int(atom_array: Any) -> np.ndarray:
        return np.asarray(atom_array.auth_seq_id).astype(int)

    def _find_fixed_indices(self, atom_array: Any) -> list[int]:
        out: list[int] = []
        chain_ids = np.asarray(atom_array.chain_id).astype(str)
        res_names = np.asarray(atom_array.res_name).astype(str)
        atom_names = np.asarray(atom_array.atom_name).astype(str)
        auth = self._auth_ids_int(atom_array)
        for chain, auth_id, res_name, atom_name in _FIXED_HOTSPOTS:
            mask = (
                (chain_ids == chain)
                & (auth == auth_id)
                & (res_names == res_name)
                & (atom_names == atom_name)
            )
            idx = np.flatnonzero(mask)
            if len(idx) != 1:
                raise ValueError(
                    f"Expected exactly one fixed hotspot {chain}:{auth_id}:{res_name}:{atom_name}, "
                    f"found {len(idx)}"
                )
            out.append(int(idx[0]))
        return out

    def _validate_p3_region(self, atom_array: Any) -> None:
        chain_ids = np.asarray(atom_array.chain_id).astype(str)
        res_names = np.asarray(atom_array.res_name).astype(str)
        auth = self._auth_ids_int(atom_array)
        for auth_id, expected_res in zip(_P3_AUTH_IDS, _P3_RESIDUES):
            mask = (chain_ids == _P3_CHAIN) & (auth == auth_id)
            names = sorted(set(res_names[mask]))
            if names != [expected_res]:
                raise ValueError(
                    f"P3 region mismatch at {_P3_CHAIN}{auth_id}: expected {expected_res}, found {names}"
                )

    def inspect(self, atom_array: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Inspect fixed hotspots and eligible P3 atoms.

        Returns:
            fixed: boolean mask of the two fixed P1/P2 hotspot atoms.
            candidates: full-array indices of eligible P3 atoms.
            areas: full-array atom SASA in A^2 (zero outside chain E).
            distances: full-array shape (n_atoms, 2) distances to P1 and P2.
        """
        n = len(atom_array)
        fixed_idx = self._find_fixed_indices(atom_array)
        self._validate_p3_region(atom_array)

        chain_ids = np.asarray(atom_array.chain_id).astype(str)
        res_names = np.asarray(atom_array.res_name).astype(str)
        atom_names = np.asarray(atom_array.atom_name).astype(str)
        elements = np.asarray(atom_array.element).astype(str)
        auth = self._auth_ids_int(atom_array)
        coords = np.asarray(atom_array.coord, dtype=np.float64)

        fixed = np.zeros(n, dtype=bool)
        fixed[fixed_idx] = True

        chain_e_idx = np.flatnonzero(chain_ids == _P3_CHAIN)
        sub = atom_array[chain_e_idx]
        sub_areas = np.asarray(sasa(sub, probe_radius=self.probe_radius), dtype=np.float64)

        areas = np.zeros(n, dtype=np.float64)
        areas[chain_e_idx] = sub_areas

        distances = np.zeros((n, 2), dtype=np.float64)
        for j, fi in enumerate(fixed_idx):
            distances[chain_e_idx, j] = np.linalg.norm(coords[chain_e_idx] - coords[fi], axis=1)

        p3_auth_mask = np.isin(auth, _P3_AUTH_IDS)
        valid_element = ~np.isin(elements, ["H", "D"])
        candidate_mask = (
            (chain_ids == _P3_CHAIN)
            & p3_auth_mask
            & valid_element
            & (areas >= self.min_atom_sasa)
            & (distances.min(axis=1) >= self.min_distance)
        )
        candidates = np.flatnonzero(candidate_mask)
        if len(candidates) == 0:
            raise ValueError("No eligible P3 hotspot atoms found in E100-105")
        return fixed, candidates, areas, distances

    def describe_atom(self, atom_array: Any, index: int) -> dict[str, Any]:
        return {
            "chain": str(atom_array.chain_id[index]),
            "auth_res_id": int(atom_array.auth_seq_id[index]),
            "model_res_id": int(atom_array.res_id[index]),
            "residue": str(atom_array.res_name[index]),
            "atom": str(atom_array.atom_name[index]),
        }

    def forward(self, data: dict[str, Any]) -> dict[str, Any]:
        atom_array = data["atom_array"]
        fixed, candidates, areas, distances = self.inspect(atom_array)
        idx = int(np.random.choice(candidates))

        output = atom_array.copy()
        mask = fixed.copy()
        mask[idx] = True
        C_HOT.set_annotation(output, mask)

        audit_path = os.environ.get("CD3_HOTSPOT_AUDIT", "").strip()
        if audit_path:
            fixed_indices = np.flatnonzero(fixed)
            record = {
                "example_id": str(data.get("example_id", data.get("name", "unknown"))),
                "fixed_hotspots": [self.describe_atom(atom_array, int(i)) for i in fixed_indices],
                "sampled_P3_hotspot": self.describe_atom(atom_array, idx),
                "P3_atom_sasa_A2": float(areas[idx]),
                "distance_to_P1_P2_A": [float(distances[idx, 0]), float(distances[idx, 1])],
            }
            with open(audit_path, "a", encoding="utf-8") as handle:
                handle.write(json.dumps(record, ensure_ascii=False) + "\n")

        return {**data, "atom_array": output}
