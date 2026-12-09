"""Import an analytic, stable Helmholtz potential with negative expansion."""
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from metal_eos_composition import mixture


class ImportStability(unittest.TestCase):
    def imported_mask(self, cv=2e8, source_status=0):
        # F = A*rho - B*rho*T - cv*T*ln(T). This gives positive P and
        # compressibility, and negative thermal expansion. All first-law
        # identities hold independently of the sign chosen for cv.
        A, B = 1e12, 1e6
        lt = [4.95 + .01*i for i in range(5)]
        lq = [4.0 + .025*i for i in range(5)]
        rows = []
        for log_t in lt:
            T = 10**log_t
            for log_q in lq:
                rho = 10**(log_q + 1.5*(log_t-6))
                P = rho*rho*(A-B*T)
                chi_r, chi_t = 2., -B*T/(A-B*T)
                delta = chi_t/chi_r
                cp = cv + P*chi_t*chi_t/(rho*T*chi_r)
                rows.append([
                    source_status, 1., rho, T, P, A*rho+cv*T,
                    B*rho+cv*(math.log(T)+1), chi_r, chi_t,
                    A*rho, cv*T, B*rho, cv, cp,
                    P*delta/(rho*T*cp), delta, 0., 0., 0., 0., 0., 0.])
        source = dict(mixture(.7, 0., metallicity=.02),
                      version="FreeEOS 3.0.0", options=[3, 223, -2],
                      logT=lt, logQ=lq, data=rows)
        with tempfile.TemporaryDirectory() as temp:
            source_path = Path(temp)/"source.json.gz"
            output_path = Path(temp)/"potential.dat"
            source_path.write_bytes(gzip.compress(json.dumps(source).encode()))
            result = subprocess.run(
                [sys.executable, str(ROOT/"scripts/import_freeeos_potential.py"),
                 str(source_path), str(output_path)],
                text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            lines = output_path.read_text().splitlines()
            data = lines[lines.index("data")+1:]
            self.assertEqual(len(data), 1)
            return int(data[0].split()[0])

    def test_stable_negative_expansion_is_admitted(self):
        self.assertEqual(self.imported_mask(), 1)

    def test_negative_heat_capacity_stays_masked(self):
        self.assertEqual(self.imported_mask(cv=-2e8), 0)

    def test_failed_source_stays_masked(self):
        self.assertEqual(self.imported_mask(source_status=1), 0)


if __name__ == "__main__":
    unittest.main()
