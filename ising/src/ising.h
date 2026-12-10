#ifndef ISING_H
#define ISING_H

#include <vector>
using namespace std;
using ll = long long;

void initializeLattice(vector<vector<int>>& lattice, int n);
ll calculateMagnetization(const vector<vector<int>>& lattice, int n);
double calculateEnergy(const vector<vector<int>>& lattice, int n);
void metropolis(
    vector<vector<int>>& lattice, 
    int n,
    double T, 
    int cycles, 
    double& reduced_energy
);
void displayLattice(const vector<vector<int>>& lattice, int n);

#endif