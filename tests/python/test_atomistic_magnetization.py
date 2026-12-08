import csv
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from NuMagSANS.SystemDesigner.AssemblyBase_Magnetization_Setter import write_atomistic_magnetization_data
from NuMagSANS.SystemDesigner.CrystalDesigner.CrystalTemplates import spinel_sphere_crystal


class AtomisticMagnetizationTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.local_objects = self.root / "RealSpaceData" / "Local_Objects"

    def write_object(self, object_id, positions, label_rows):
        object_dir = self.local_objects / f"Object_{object_id}"
        object_dir.mkdir(parents=True)
        np.savetxt(object_dir / "pos.csv", positions, delimiter=",", header="x,y,z", comments="")
        with (object_dir / "atomtype.csv").open("w", newline="") as file:
            writer = csv.writer(file)
            writer.writerow(["atom_index", "atomtype"])
            writer.writerows(label_rows)

    def test_atom_indices_and_angle_functions_preserve_position_order(self):
        positions = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]])
        self.write_object(1, positions, [(2, "Fe_A"), (0, "Fe_B"), (3, "Fe_B"), (1, "O")])

        summary = write_atomistic_magnetization_data(
            self.local_objects,
            {
                "Fe_A": {"magnitude": 5.0, "theta": np.pi},
                "Fe_B": {"magnitude": 5.0, "theta": np.pi / 2, "phi": lambda x, y, z: np.pi * x / 6},
                "O": {"magnitude": 0.0},
            },
        )

        mag_dir = self.local_objects.parent / "LocalMagData"
        self.assertEqual(Path(summary["mag_dir"]), mag_dir)
        data = np.loadtxt(mag_dir / "Object_1" / "m_1.csv")
        np.testing.assert_array_equal(data[:, :3], positions)
        np.testing.assert_allclose(data[:, 3:], [[5, 0, 0], [0, 0, 0], [0, 0, -5], [0, 5, 0]], atol=1e-12)

    def test_invalid_second_object_preserves_existing_magnetic_data(self):
        self.write_object(1, [[0, 0, 0]], [(0, "O")])
        self.write_object(2, [[1, 0, 0]], [(0, "Fe_B")])
        mag_dir = self.local_objects.parent / "LocalMagData"
        existing_file = mag_dir / "Object_1" / "m_1.csv"
        existing_file.parent.mkdir(parents=True)
        existing_file.write_text("0 0 0 0 0 1\n")

        with self.assertRaisesRegex(ValueError, "Fe_B.*magnitude"):
            write_atomistic_magnetization_data(self.root, {"O": {"magnitude": 0}})

        self.assertEqual(existing_file.read_text(), "0 0 0 0 0 1\n")
        self.assertFalse((mag_dir / "Object_2").exists())

    def test_seeded_spinel_vacancies_remove_only_octahedral_sites(self):
        # A and B share a label so the selection must use the crystallographic site index.
        parameters = dict(a=0.835, R=1.5, u=0.25, atomtype_A="Fe", atomtype_B="Fe", atomtype_O="O")
        full = spinel_sphere_crystal(**parameters)
        diluted = spinel_sphere_crystal(**parameters, b_vacancy_fraction=1 / 6, vacancy_seed=42)
        repeated = spinel_sphere_crystal(**parameters, b_vacancy_fraction=1 / 6, vacancy_seed=42)

        def sites(crystal):
            return set(zip(crystal["n1"], crystal["n2"], crystal["n3"], crystal["base_atom_index"]))

        full_sites = sites(full)
        removed = full_sites - sites(diluted)
        b_sites = {site for site in full_sites if 8 <= site[3] < 24}
        self.assertEqual(len(removed), round(len(b_sites) / 6))
        self.assertTrue(removed <= b_sites)
        self.assertEqual(sites(diluted), sites(repeated))
