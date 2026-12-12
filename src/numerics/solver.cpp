#include <Eigen/Dense>
#include <string>
#include <cmath>
#include <algorithm>
#include <limits>
#include "core/constants.hpp"
#include "core/types.hpp"
#include "thermo/statSum.hpp"
#include "numerics/solver.hpp"

#include <iostream>

using namespace EquilibriumSolver;

//StatSumCache
StatSumCache::StatSumCache(const Mixture& mixture):mixture(mixture) {}

void StatSumCache::update(double temperature){
  if (temperature == cached_temperature) return;
  Eigen::VectorXd statsums(this->mixture.get_components().size());
  int k = 0;
  for (const auto& comp : this->mixture.get_components()) {
    statsums(k) = StatSum::log_total(comp, temperature);
    k++;
  }
  this->lnZ_ = statsums;
  this->cached_temperature = temperature;
}

//EquilibriumSystem
EquilibriumSystem::EquilibriumSystem(const Mixture& mixture,
                                     const StatSumCache& statsums,
                                     const MixtureParameters& params)
  : mixture(mixture),
    statsums(statsums),
    params(params),
    Ns_(static_cast<int>(mixture.get_components().size())),
    Ne_(static_cast<int>(mixture.get_elements().size())) 
{}

Eigen::VectorXd EquilibriumSystem::compute_concentrations(const Eigen::VectorXd& gamma) const {
  double coeff = params.pressure / (K * params.temperature);
  Eigen::VectorXd to_exp =( this->statsums.get_lnZ() + 
                           this->mixture.get_stoichiometry().cast<double>()  * gamma).array();// + std::log(coeff);
  return to_exp.array().exp();
}

Eigen::VectorXd EquilibriumSystem::compute_residuals(const Eigen::VectorXd& x,
                                                     const Eigen::VectorXd& concentrations) const {
  int n = this->system_size();
  Eigen::VectorXd residuals = Eigen::VectorXd::Zero(n);
  //upgrade available:
  //init_frac * exp-> init_conc
  //conc - init_conc
  residuals.head(Ne_) = concentrations.transpose() * this->mixture.get_stoichiometry().cast<double>() - 
             (this->params.initial_mole_fractions.transpose() * this->mixture.get_stoichiometry().cast<double>()) * std::exp(x(Ne_));
  residuals(Ne_) = concentrations.sum() - params.pressure / (K * params.temperature);
  return residuals;
}

Eigen::MatrixXd EquilibriumSystem::compute_jacobian(const Eigen::VectorXd& x,
                                                    const Eigen::VectorXd& concentrations) const {
  auto& phi = this->mixture.get_stoichiometry();
  int n = this->system_size();
  Eigen::MatrixXd J = Eigen::MatrixXd::Zero(n,n);
  for (int i = 0; i < Ne_; ++i) {
    for (int j = 0; j < Ne_; ++j) {
      Eigen::VectorXd prod = phi.col(i).cwiseProduct(phi.col(j)).cast<double>();
      J(i,j) = prod.dot(concentrations);
    }
  }
  J.col(Ne_).head(Ne_) = -std::exp(x(Ne_)) * this->params.initial_mole_fractions.transpose() * phi.cast<double>();
  J.row(Ne_).head(Ne_) = concentrations.transpose() * phi.cast<double>();
  J(Ne_,Ne_) = 0.0;
  return J; 

}

//NewtonSolver
SolverResult NewtonSolver::solve(const EquilibriumSystem& system,
                                 const Eigen::VectorXd& initial_guess) {
  const int n = system.system_size();
  const double scale = system.get_params().pressure / (K * system.get_params().temperature);
  if (!(scale > 0) || !std::isfinite(scale))
    throw std::invalid_argument("Invalid pressure or temperature");
  if (initial_guess.size() != n || !initial_guess.allFinite())
    throw std::invalid_argument("Invalid Newton initial guess");

  Eigen::VectorXd x = initial_guess;
  Eigen::VectorXd concentrations;
  Eigen::VectorXd residuals;
  SolverResult res;
  for (size_t iter = 0; ; ++iter) {
    // All returned quantities refer to this same iterate.
    concentrations = system.compute_concentrations(x.head(n - 1));
    residuals = system.compute_residuals(x, concentrations) / scale;
    res.iterations = static_cast<int>(iter);
    res.final_residual = residuals.norm();
    if (!concentrations.allFinite() || !residuals.allFinite() ||
        !std::isfinite(res.final_residual)) {
      res.err_msg = "Non-finite concentrations or residuals";
      break;
    }
    if (res.final_residual <= options.residual_tolerance) {
      res.success = true;
      break;
    }
    if (iter >= options.max_iter) {
      res.err_msg = "Maximum Newton iterations reached";
      break;
    }
    const Eigen::MatrixXd jacobian = system.compute_jacobian(x, concentrations) / scale;
    if (!jacobian.allFinite()) {
      res.err_msg = "Non-finite Jacobian";
      break;
    }
    Eigen::VectorXd dx = jacobian.partialPivLu().solve(residuals);
    if (!dx.allFinite()) {
      res.err_msg = "Non-finite Newton step";
      break;
    }
    // Limit the last coordinate's displacement by scaling the entire
    // Newton direction, not by clipping a single coordinate.
    // This preserves the descent direction for the residual merit function.
    bool accepted = false;
    double lambda = std::abs(dx(n - 1)) > 2.0
                  ? 2.0 / std::abs(dx(n - 1)) : 1.0;
    for (size_t i = 0; i < 80; ++i, lambda *= 0.5) {
      const Eigen::VectorXd trial = x - lambda * dx;
      if (!trial.allFinite()) continue;
      const Eigen::VectorXd trial_conc = system.compute_concentrations(trial.head(n - 1));
      const Eigen::VectorXd trial_res = system.compute_residuals(trial, trial_conc) / scale;
      if (trial_conc.allFinite() && trial_res.allFinite() &&
          trial_res.norm() <= (1.0 - 1e-4 * lambda) * res.final_residual) {
        if ((trial - x).norm() <= options.step_tolerance &&
            trial_res.norm() > options.residual_tolerance) {
          res.err_msg = "Newton stagnated before residual convergence";
          break;
        }
        x = trial;
        accepted = true;
        break;
      }
    }
    if (!accepted) {
      if (res.err_msg.empty()) res.err_msg = "Newton line search failed";
      break;
    }
  }

  res.concentrations = concentrations;
  res.chemical_potentials = x.head(n - 1);
  res.log_total_density = x(n - 1);
  return res;
}

//InitialGuessFinder
Eigen::VectorXd InitialGuessFinder::find(const Mixture& mixture,
                                         const StatSumCache& statsums,
                                         const MixtureParameters& params) {
  int Ne = mixture.get_elements().size();
  Eigen::VectorXd initial_guess = Eigen::VectorXd::Zero(Ne + 1);
  double n_sigma_0 = params.pressure / (K * params.temperature);
  initial_guess.head(Ne) = solve_for_gamma(mixture, statsums.get_lnZ(), params.initial_mole_fractions, n_sigma_0);

  initial_guess(Ne) = std::log(n_sigma_0);
  return initial_guess;
}

Eigen::VectorXd InitialGuessFinder::solve_for_gamma(const Mixture& mixture,
                                                    const Eigen::VectorXd& lnZ,
                                                    const Eigen::VectorXd& initial_chi,
                                                    const double& n_sigma_0){
  int Ns = mixture.get_components().size();
  const Eigen::MatrixXi& phi = mixture.get_stoichiometry();
 // std::vector<int> select = select_equations(mixture, initial_chi);
  Eigen::VectorXd b = Eigen::VectorXd::Zero(Ns);
  for(int i = 0; i < Ns; ++i){
    if(initial_chi[i] == 0) {
      b(i) = std::log(1e-9) - lnZ(i) + std::log( n_sigma_0 );
    } else {
      b(i) = std::log(initial_chi(i)) - lnZ(i) + std::log( n_sigma_0 );
    }
  }
  //Eigen::MatrixXd A = Eigen::MatrixXd::Zero(Ne, Ne);
  /*for(int i = 0; i < Ne; ++i){
    A.row(i) = phi.row(select[i]).cast<double>();
  }*/
  return phi.cast<double>().bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b);

}

std::vector<int> InitialGuessFinder::select_equations(const Mixture& mixture,
                                 const Eigen::VectorXd& initial_chi) {
  int n = mixture.get_components().size();
  int r = mixture.get_elements().size();
  const Eigen::MatrixXi& stoichiometry = mixture.get_stoichiometry();
  Eigen::VectorXi select = Eigen::VectorXi::Zero(n);
  select.head(r) = Eigen::VectorXi::Ones(r);

  Eigen::VectorXi indices = Eigen::VectorXi::LinSpaced(n, 0, n - 1);
  std::sort(indices.data(), indices.data() + indices.size(),
            [&initial_chi](int i1, int i2) { return initial_chi[i1] < initial_chi[i2]; });

  for(int i = r; i < n; ++i){
    double chi = initial_chi(i);
    if (chi == 0.0) continue;
    for(const auto& k : indices) {
      if (k > r - 1) continue;
      if (static_cast<bool>(select(k)) && chi > initial_chi(k) && stoichiometry(i, k) != 0) {
        select(k) = false;
        select(i) = true;
        break;
      }
    }
  }
  std::vector<int> res;
  for(int i = 0; i < select.size(); ++i){
    if(select(i) == 1) {res.push_back(i);}
  }
  return res;
}

EquilibriumCalculator::EquilibriumCalculator(const Mixture& mixture)
  : mixture(mixture), statsum_cache(mixture) {}

//EquilibriumCalculator

std::vector<SolverResult> EquilibriumCalculator::calculate(const SolverParameters& params) {
  if (params.temperature.empty() || params.max_iter <= 0 ||
      !std::isfinite(params.residual_tolerance) || params.residual_tolerance <= 0 ||
      !std::isfinite(params.step_tolerance) || params.step_tolerance <= 0)
    throw std::invalid_argument("Invalid solver parameters");
  std::vector<SolverResult> results;
  MixtureParameters mix_params;
  mix_params.pressure = params.pressure;
  mix_params.initial_mole_fractions = params.initial_mole_fractions;
  for (double T : params.temperature){
    double prev_T = this->statsum_cache.get_cached_temperature();
    mix_params.temperature = T;
    mix_params.validate();
    if (mix_params.initial_mole_fractions.size() != static_cast<Eigen::Index>(mixture.get_components().size()))
      throw std::invalid_argument("Composition size does not match components");
    this->statsum_cache.update(T);
    EquilibriumSystem system(this->mixture, this->statsum_cache, mix_params);

    NewtonSolver solver;
    solver.set_options(params);
    
    Eigen::VectorXd initial_guess = Eigen::VectorXd::Zero(system.get_Ne() + 1);
    // Reuse a converged state only for a small relative temperature change.
    // Keep the absolute cap as an additional safeguard at high temperatures.
    if (!results.empty() && results.back().success && prev_T > 0.0 &&
        std::abs(T - prev_T) <= std::min(1000.0, 0.1 * prev_T)) {
      initial_guess.head(system.get_Ne()) = results[(results.size() - 1)].chemical_potentials;
      initial_guess(system.get_Ne()) = results[(results.size() - 1)].log_total_density;
    } else {
      initial_guess = InitialGuessFinder::find(mixture, this->statsum_cache, mix_params);
    }
    auto result = solver.solve(system, initial_guess);
  /*results.concentrations = EquilibriumUtils::potentials_to_concentrations(results.chemical_potentials,
                                                                         this->statsum_cache.get_lnZ(),
                                                                         mixture.get_stoichiometry());*/
    if (result.success)
      result.mole_fractions = EquilibriumUtils::concentrations_to_mole_fractions(result.concentrations, result.total_density());
    else
      result.mole_fractions = Eigen::VectorXd::Constant(result.concentrations.size(), std::numeric_limits<double>::quiet_NaN());
    results.push_back(std::move(result));
  }
  return std::move(results);
}
//EquilibriumUtils

Eigen::VectorXd EquilibriumUtils::concentrations_to_mole_fractions(const Eigen::VectorXd& concentrations,  double total_density) {
  return concentrations / total_density;

}



