#include "ising.h"
#include <iostream>
#include <cmath>
#include <random> 
#include <vector>
#include <fstream>
using namespace std;

inline constexpr double k_B = 1.380649e-23;
inline constexpr double J = 1.0; 

void initializeLattice(vector<vector<int>>& lattice, int n) {
    random_device rd;
    mt19937 gen(rd());

    uniform_int_distribution<int> distrib(0, 1); // for RNG purposes, as lattice spins are random

    for (int i = 0; i < n; i++) { // lattice creation
        for (int j = 0; j < n; j++) {
            int x = distrib(gen);
            if (x > 0) lattice[i][j]++;
            else lattice[i][j]--;
        }
    }

    for (int i = 0; i < n; i++) { // lattice output
        for (int j = 0; j < n; j++) {
            cout << lattice[i][j] << " ";
        } 
        cout << endl; 
    }
}

ll calculateMagnetization(const vector<vector<int>>& lattice, int n) {
    ll magnetization = 0;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            magnetization += lattice[i][j];
        }
    }

    return magnetization;
}

double calculateEnergy(const vector<vector<int>>& lattice, int n) {
    double ising_hamiltonian_energy = 0; // where J = 1

    for (int i = 0; i < n; i++) { // energy calculation with down-and-right sweep
        for (int j = 0; j < n; j++) {

            if (j + 1 < n) { // right neighbor check
                ising_hamiltonian_energy -=
                    lattice[i][j] * lattice[i][j+1];
            }

            if (i + 1 < n) { // bottom neighbor check
                ising_hamiltonian_energy -=
                    lattice[i][j] * lattice[i+1][j];
            }
        }
    }

    return ising_hamiltonian_energy;
}

void metropolis(vector<vector<int>>& lattice, int n, double T, int cycles, double& reduced_energy) {

    random_device rd;
    mt19937 gen(rd());

    uniform_int_distribution<int> row_distrib(0, n-1);
    uniform_int_distribution<int> col_distrib(0, n-1);
    uniform_real_distribution<double> prob(0.0, 1.0);

    ofstream flip_file("flip_log.csv");
    ofstream sweep_file("sweep_summary.csv");

    flip_file << "sweep,attempt,row,col,old_spin,dE,probability,random_number,accepted,new_spin\n";
    sweep_file << "sweep,magnetization,magnetization_per_spin,reduced_energy,energy_per_spin\n";

    for (int c = 0; c < cycles; c++) {

        for (int k = 0; k < n * n; k++) {

            int i = row_distrib(gen);
            int j = col_distrib(gen);

            int old_spin = lattice[i][j];

            double dE = 0;

            if (i > 0) dE += lattice[i-1][j];
            if (i + 1 < n) dE += lattice[i+1][j];
            if (j > 0) dE += lattice[i][j-1];
            if (j + 1 < n) dE += lattice[i][j+1];

            dE *= 2 * old_spin;

            double P = (dE <= 0) ? 1.0 : exp((-J * dE) / (k_B * T));
            double r = prob(gen);

            bool accepted = (r < P);

            if (accepted) {
                lattice[i][j] *= -1;
                reduced_energy += dE;
            }

            flip_file << c + 1 << ","
                      << k + 1 << ","
                      << i << ","
                      << j << ","
                      << old_spin << ","
                      << dE << ","
                      << P << ","
                      << r << ","
                      << accepted << ","
                      << lattice[i][j] << "\n";
        }

        ll M = calculateMagnetization(lattice, n);

        sweep_file << c + 1 << ","
                   << M << ","
                   << static_cast<double>(M) / (n * n) << ","
                   << reduced_energy << ","
                   << reduced_energy / (n * n) << "\n";
    }

    flip_file.close();
    sweep_file.close();
}

void displayLattice(const vector<vector<int>>& lattice, int n) {
    cout << "\n========== FINAL LATTICE ==========\n";

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            cout << lattice[i][j] << " ";
        }
        cout << "\n";
    }
}