import numpy as np

from lfdft.io import separator_string


def _print_scf_info(scf, out):
    out.write(separator_string("SCF"))
    out.write(f"maxiter: {scf.maxiter}\n")
    out.write(f"density_error_tol (e / # electrons): {scf.density_error_tol}\n")
    out.write(f"energy_error_tol (eV / # electrons): {scf.energy_error_tol}\n")


class SCF:
    def __init__(self, p, out):
        self.maxiter = p["max_scf_iter"]
        self.density_error_tol = p["density_error_tol"]
        self.energy_error_tol = p["energy_error_tol"]

        self.out = out

        self.total_energy = list()
        self.density_error = 100.0

        # _print_scf_info(self, out)

    def run(self, wfs, hamiltonian, density, fn):
        """
        1)
        update wfs based on hamiltonian
        orthogonalizes if needed
        2)
        calculate new density from updated wfs
        mix with previous density

        3) update the hamiltonian based on the new density
        4) update energies and check convergence
        """
        self.out.write(separator_string("SCF LOOP"))
        self.out.write(
            "{} | {} | {} | {} | {}\n".format(
                "iteration", "Q", "Energy", "Density Error", "Energy Error"
            )
        )
        for i in range(1, self.maxiter + 1):
            wfs.iterate(hamiltonian)
            density.update(wfs)
            hamiltonian.update(density)

            if self.converged(i, hamiltonian, wfs, density):
                break
        self.out.write(separator_string())

    def converged(self, i, hamiltonian, wfs, density):
        energy = hamiltonian.hartree.e + hamiltonian.xc.e + wfs.energy
        self.total_energy.append(energy)
        q = density.get_total_charge()
        self.density_error = density.mixer.get_error() / density.rho.sum()

        if i >= 3:
            self.energy_error = np.ptp(self.total_energy[-3:]) / q

            txt = (
                f"{i:3d}  {q:0.3f}  {energy:0.5f}  "
                f"{self.density_error:0.5e}  {self.energy_error:0.5e}\n"
            )
            self.out.write(txt)

            if (
                self.density_error < self.density_error_tol
                and self.energy_error < self.energy_error_tol
            ):
                converged = True
            else:
                converged = False
        else:
            txt = "{:3d}  {:0.3f}  {:0.5f}  {:0.5e}  {}\n".format(
                i, q, self.total_energy[-1], self.density_error, "   --"
            )
            self.out.write(txt)
            converged = False

        return converged
