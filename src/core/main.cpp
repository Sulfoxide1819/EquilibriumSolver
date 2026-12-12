#include <iostream>
#include <fstream>
#include <vector>
#include <iomanip>
#include <algorithm>
#include <cmath>
#include <limits>
#include <filesystem>
#include <Eigen/Dense>
#include "core/constants.hpp"
#include "core/types.hpp"
#include "thermo/statSum.hpp"
#include "numerics/solver.hpp"
#include "core/parse_utils.hpp"
#include "core/input.hpp"

using namespace EquilibriumSolver;
using namespace std;

int main(int argc, char* argv[]) {
  try {
    if(argc < 2) throw std::runtime_error("First argument must be configuration file");
    ifstream config_file(argv[1]);
    nlohmann::json config = nlohmann::json::parse(config_file);
    Read read(config);
    vector<Component> components = read.components();
    cout << "=== Starting Equilibrium Solver ===" << endl;
    SolverParameters params = read.params();

    ifstream f("../data/molecules.json");
    nlohmann::json data = nlohmann::json::parse(f);
    // Optional experiment: use the existing quadratic anharmonic oscillator
    // for a neutral diatomic species, without changing the database on disk.
    // The configuration coefficient is in cm^-1; molecular data use m^-1.
    if (config.contains("vibrational_anharmonicity_cm1")) {
      const auto& overrides = config.at("vibrational_anharmonicity_cm1");
      if (!overrides.is_object())
        throw runtime_error("'vibrational_anharmonicity_cm1' must be an object");
      for (const auto& entry : overrides.items()) {
        const auto it = std::find_if(components.begin(), components.end(),
          [&](const Component& comp) { return comp.name == entry.key(); });
        if (it == components.end() || !data.contains(entry.key()))
          throw runtime_error("Unknown component in vibrational override: " + entry.key());
        auto& species = data.at(entry.key());
        const auto& frequencies = species.at("vibrational_freq");
        if (species.at("is_atomic").get<bool>() || !frequencies.is_array() ||
            frequencies.size() != 1 || species.at("dissociation_energy").get<double>() <= 0)
          throw runtime_error("Anharmonic override requires a neutral diatomic model: " + entry.key());
        if (!entry.value().is_number())
          throw runtime_error("Anharmonicity coefficient must be numeric: " + entry.key());
        const double wx = entry.value().get<double>() * 100.0;
        const double omega = frequencies.at(0).get<double>();
        // Existing oscillator sums v=0..39. Require increasing energies
        // throughout that range, so no decreasing branch can be sampled.
        if (!std::isfinite(wx) || wx <= 0 || !std::isfinite(omega) ||
            omega <= 78.0 * wx)
          throw runtime_error("Invalid anharmonic coefficient for current v cutoff: " + entry.key());
        species["anharmonic_constants_2"] = nlohmann::json::array({wx});
      }
    }
    for(auto& comp : components){
        MixtureBuild::pull_properties(data, comp);
    }
    // Optional per-species truncation of the electronic spectrum.
    // The energy zero and all other thermodynamic parameters are unchanged.
    if (config.contains("electronic_levels")) {
      const auto& selections = config.at("electronic_levels");
      if (!selections.is_object())
        throw runtime_error("'electronic_levels' must be an object");
      for (const auto& entry : selections.items()) {
        auto it = std::find_if(components.begin(), components.end(),
          [&](const Component& comp) { return comp.name == entry.key(); });
        if (it == components.end())
          throw runtime_error("Unknown component in electronic_levels: " + entry.key());
        if (!entry.value().is_number_integer())
          throw runtime_error("Electronic level count must be an integer: " + entry.key());
        const auto count = entry.value().get<long long>();
        if (count < 1 || static_cast<unsigned long long>(count) > it->energy_levels.size())
          throw runtime_error("Electronic level count outside available spectrum: " + entry.key());
        std::stable_sort(it->energy_levels.begin(), it->energy_levels.end(),
          [](const Component::EnergyLevel& a, const Component::EnergyLevel& b) {
            return a.energy < b.energy;
          });
        it->energy_levels.resize(static_cast<size_t>(count));
      }
    }
    vector<Element> elements = MixtureBuild::get_elements(data, components);
    for(auto& el : elements) {
      MixtureBuild::get_stoichiometry(data, el, components);
    }   
 // Mixture init
    Mixture mixture(components, elements);
    //Calculator init
    EquilibriumCalculator calculator(mixture);

    
    
    params.max_iter = config.value("max_iter", 1000);
    params.residual_tolerance = config.value("residual_tolerance", 1e-10);
    params.step_tolerance = config.value("step_tolerance", 1e-13);

//OUTPUT
    vector<SolverResult> results = calculator.calculate(params);
    SolverResult result = results[0];

    filesystem::path path(argv[1]);
    ofstream outfile(path.replace_extension(".csv"));
    if(!outfile.is_open()){
      throw runtime_error("Cannot open file for writing!");
    }

    outfile << setprecision(std::numeric_limits<double>::max_digits10);
    outfile << "T";
    size_t size = components.size();
    for(size_t i = 0; i < size; ++i){
      outfile << "," << components[i].name;
    }
    outfile << endl;

    filesystem::path diagnostics_path(argv[1]);
    diagnostics_path.replace_extension(".diagnostics.csv");
    ofstream diagnostics(diagnostics_path);
    if (!diagnostics) throw runtime_error("Cannot open diagnostics file");
    diagnostics << setprecision(std::numeric_limits<double>::max_digits10)
                << "T,success,iterations,normalized_residual";
    for (const auto& comp : components) diagnostics << ",lnZ_" << comp.name;
    diagnostics << '\n';
    bool all_success = true;
    size_t k = 0;
    for(const SolverResult& res : results){
      outfile << params.temperature[k];
      for(size_t i = 0; i < size; ++i){
        outfile << "," << res.mole_fractions(i);
      }
      outfile << '\n';
      diagnostics << params.temperature[k] << ',' << res.success << ','
                  << res.iterations << ',' << res.final_residual;
      for (const auto& comp : components)
        diagnostics << ',' << StatSum::log_total(comp, params.temperature[k]);
      diagnostics << '\n';
      if (!res.success) {
        all_success = false;
        cerr << "T=" << params.temperature[k] << " K: " << res.err_msg << '\n';
      }
      ++k;
    }
    outfile.close();

    cout << "=========================================\n";
    cout << "Equilibrium Composition Calculation\n";
    cout << "=========================================\n";
    cout << "Parameters:\n";
    cout << "  Pressure: " << params.pressure << " Pa\n";
    cout << "  Temperature: " << params.temperature[0] << " K\n";
    cout << "  Initial composition (mole fractions):\n";
    for (size_t i = 0; i < components.size(); ++i) {
      cout << "    " << components[i].name << ": " << params.initial_mole_fractions(i) << "\n";
    }
    cout << "\nResults:\n";
    cout << "  Success: " << (result.success ? "Yes" : "No") << "\n";
    if (!result.success) {
      cout << "  Error: " << result.err_msg << "\n";
    }
    cout << "  Iterations: " << result.iterations << "\n";
    cout << "  Final normalized residual: " << result.final_residual << "\n";
    cout << "  Total density: " << result.total_density() << " particles/m^3\n";
    cout << "\nEquilibrium composition:\n";
       
    for (int i = 0; i < result.mole_fractions.size(); ++i) {
      cout << "  " << components[i].name << ":\n";
      cout << "    Mole fraction: " << result.mole_fractions(i) << "\n";
      cout << "    Concentration: " << result.concentrations(i) << " particles/m^3\n";
    }
      
    cout << "\nChemical potentials (gamma):\n";
    for (int i = 0; i < result.chemical_potentials.size(); ++i) {
      cout << "  " << elements[i].name << ": " << result.chemical_potentials(i) << "\n";
    }
   /* for(auto res : results){
      cout << res.iterations << "\n";
    }*/
    if (!all_success) return 2;
  } catch (const exception& e) {
    cerr << "Error: " << e.what() << endl;
    return 1;
  }
 
  return 0;
}
