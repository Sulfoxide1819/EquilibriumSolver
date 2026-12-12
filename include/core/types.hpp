#pragma once
#include <string> 
#include <vector>
#include <Eigen/Dense>
#include <memory>
#include "thermo/models.hpp"
struct Component {
  Component(std::string name):name(name){}
  Component(const Component&) = delete;
  Component& operator=(const Component&) = delete;
  Component(Component&& other) noexcept
    : name(std::move(other.name)),
      molar_mass(other.molar_mass),
      dissociation_energy(other.dissociation_energy),
      vibrational_freq(std::move(other.vibrational_freq)),
      rotational_const(other.rotational_const),
      symmetry_factor(other.symmetry_factor),
      is_atomic(other.is_atomic),
      is_charged(other.is_charged),
      vib_model(std::move(other.vib_model)),
      energy_levels(std::move(other.energy_levels)) {}
 
  std::string name;
  double molar_mass = 0;
  double dissociation_energy = 0;//[J/mol]
  std::vector<double> vibrational_freq;
  double rotational_const = 0;// []
  int symmetry_factor = 1;
  
  bool is_atomic = false;
  bool is_charged = false;

  std::unique_ptr<VibrationalModel> vib_model;

  struct EnergyLevel {
    std::string state;
    double energy;
    int degeneracy;
  };
  std::vector<EnergyLevel> energy_levels;
 
 // Eigen::MatrixXd anharmonic_constants_2;

  double reduced_gibbs_energy = 0.0;
  double d_entalpy_0 = 0.0;
};


struct Element {
  Element(std::string name): name(name){}
  std::string name;
  std::vector<int> stoichiometry;
  //Eigen::VectorXi stoichiometry;
};

class Mixture {
public:
  Mixture(const std::vector<Component>& components, 
          const std::vector<Element>& elements)
  : components(components), elements(elements) {

  int n = components.size();
  int m = elements.size();
  Eigen::MatrixXi phi = Eigen::MatrixXi::Zero(n,m);
  for(int j = 0; j < m; ++j) {
    for(int i = 0; i < n; ++i) {
      phi(i,j) = elements[j].stoichiometry[i];
    }
  }
  this->stoichiometry_matrix = phi;
}
  const std::vector<Component>& get_components() const { return components;}
  const std::vector<Element>& get_elements() const { return elements;}
  const Eigen::MatrixXi& get_stoichiometry() const { return stoichiometry_matrix; }
private:
  const std::vector<Component>& components;
  std::vector<Element> elements;
  Eigen::MatrixXi stoichiometry_matrix;

};
