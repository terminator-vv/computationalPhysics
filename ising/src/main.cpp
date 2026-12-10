#include <iostream>
#include "ising.h"
#include <vector>
#include <random>

using namespace std;
using ll = long long; 

inline constexpr double k_B = 1.380649e-23; // boltzmann constant
inline constexpr double J = 1.0; // set to 1 for convenience


int main() {
    int n = 3;
    int cycles = 1;
    double T = 20.0; // Kelvin

    vector<vector<int>> lattice(n, vector<int>(n, 0));

    cout << "INITIAL LATTICE:\n";
    initializeLattice(lattice, n);

    double reduced_energy = calculateEnergy(lattice, n);

    cout << "\nInitial magnetization: "
         << calculateMagnetization(lattice, n) << "\n";

    cout << "Initial reduced energy: "
         << reduced_energy << "\n";

    metropolis(lattice, n, T, cycles, reduced_energy);

    displayLattice(lattice, n);

    cout << "\nFinal magnetization: "
         << calculateMagnetization(lattice, n) << "\n";

    cout << "Final reduced energy: "
         << reduced_energy << "\n";

    cout << "Recalculated energy: "
         << calculateEnergy(lattice, n) << "\n";
     
     if (abs(reduced_energy - calculateEnergy(lattice, n)) < 1e-9) {
     cout << "Energy consistency check: PASSED\n";
     } else {
     cout << "Energy consistency check: FAILED\n";
     }

    return 0;
}