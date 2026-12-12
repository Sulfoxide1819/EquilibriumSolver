#include <numbers>
#include <cmath>
#include <stdexcept>
#include "thermo/statSum.hpp"
#include "core/constants.hpp"
#include "core/types.hpp"

#include <iostream>

double fromJANAF(const Component& comp, double T, int n);
using std::numbers::pi;
double StatSum::translational (const Component& comp, double T) {
  double base = 2 * pi * K * T / (h * h) * comp.molar_mass / NA; 
  double Z_tr = std::pow(base, 1.5);
  return std::pow(base, 1.5);
}
double StatSum::rotational(const Component& comp, double T) {
  if (comp.is_atomic) return 1.0;
  double Z_rot = K * T / (c * h * comp.symmetry_factor * comp.rotational_const);
  return Z_rot;
}

double StatSum::vibrational(const Component& comp, double T) {
  if(comp.is_atomic) return 1.0;
  double Z_vib = comp.vib_model->compute(T);
  return Z_vib;
}

double StatSum::electronic(const Component& comp, double T){
  if(comp.energy_levels.empty()){ return 1.0; }
  double Z_el = 0;
  for(const auto& level : comp.energy_levels){
    double to_exp_term = -h * c * level.energy * 100.0 / (K * T);
    Z_el += level.degeneracy * std::exp(to_exp_term);
  }
  return Z_el;
}

double StatSum::log_total(const Component& comp, double T) {
  if (!std::isfinite(T) || T <= 0)
    throw std::invalid_argument("Temperature must be finite and positive");
  double result = comp.dissociation_energy / (K * T * NA);
  for (double z : {translational(comp, T), rotational(comp, T),
                   vibrational(comp, T), electronic(comp, T)}) {
    if (!std::isfinite(z) || z <= 0)
      throw std::runtime_error("Invalid partition function for " + comp.name);
    result += std::log(z);
  }
  if (!std::isfinite(result))
    throw std::runtime_error("Invalid log partition function for " + comp.name);
  return result;
}

double StatSum::total(const Component& comp, double T) {
  return std::exp(log_total(comp, T));
}
