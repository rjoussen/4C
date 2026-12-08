// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_io_input_parameter_container.templates.hpp"
#include "4C_linalg_serialdensematrix.hpp"
#include "4C_linalg_tensor_conversion.hpp"
#include "4C_linalg_tensor_generators.hpp"
#include "4C_linalg_utils_densematrix_funct.hpp"
#include "4C_mat_inelastic_defgrad_factors_service.hpp"
#include "4C_mat_inelastic_defgrad_factors_test_utils_test.hpp"
#include "4C_mat_multiplicative_split_defgrad_elasthyper.hpp"
#include "4C_mat_multiplicative_split_defgrad_elasthyper_test_utils_test.hpp"
#include "4C_mat_trait_plastic.hpp"
#include "4C_structure_new_enum_lists.hpp"
#include "4C_unittest_utils_assertions_test.hpp"
#include "4C_utils_enum.hpp"
#include "4C_utils_numerical_evaluation_methods.hpp"
#include "4C_utils_singleton_owner.hpp"

#include <cmath>
#include <memory>
#include <optional>
#include <tuple>

namespace
{
  using namespace FourC;
  using namespace MultiplicativeSplitDefgradElastHyperTestUtils;
  namespace ViscoplastUtils = Mat::InelasticDefgradTransvIsotropElastViscoplastUtils;

  /// state of the Gauss point
  enum class PlasticState
  {
    elastic,  //< stress below the yield stress, no inelastic deformation
    plastic   //< viscoplastic flow
  };

  /// coupling of the material to the temperature
  enum class TemperatureCoupling
  {
    /// no temperature in the parameter list and no thermal expansion (like solid-only simulations)
    without_temperature,
    /// temperature different from the reference temperature and thermal expansion
    with_temperature
  };

  constexpr int matid_fiber_reader = first_free_matid;
  constexpr int matid_viscoplastic_law = first_free_matid + 1;
  constexpr int matid_viscoplastic_factor = first_free_matid + 2;
  constexpr int matid_multiplicative_split = first_free_matid + 3;

  constexpr double ref_temperature = 293.0;
  constexpr double temperature = 313.0;
  constexpr double time_step_size = 1.0e-6;

  /// set up the multiplicative split with an ElastHyper material with the given elastic summands,
  /// the viscoplastic factor with the given material behavior and the thermal expansion of the
  /// given temperature coupling
  void set_up_materials(const ElasticSummands elastic_summands,
      const ViscoplastUtils::MatBehavior mat_behavior,
      const TemperatureCoupling temperature_coupling)
  {
    set_up_elast_hyper(elastic_summands);

    // only provides the fiber direction of the Hill yield criterion of the viscoplastic factor. It
    // uses the free element fiber, which differs from the fiber of the transversely isotropic
    // elastic summand such that a mix-up of both directions is detected.
    insert_material(matid_fiber_reader,
        Core::Materials::MaterialType::mes_couptransverselyisotropic,
        transv_iso_data(1.0, 1.0, 1.0, matid_structural_tensor_strategy, free_fiber_id));

    Core::IO::InputParameterContainer viscoplastic_law_data;
    viscoplastic_law_data.add("STRAIN_RATE_PREFAC", 1.0);
    viscoplastic_law_data.add("STRAIN_RATE_EXP_FAC", 0.014);
    viscoplastic_law_data.add("INIT_YIELD_STRENGTH", 792.0);
    viscoplastic_law_data.add("ISOTROP_HARDEN_PREFAC", 510.0);
    viscoplastic_law_data.add("ISOTROP_HARDEN_EXP", 0.26);
    viscoplastic_law_data.add("REF_TEMPERATURE", ref_temperature);
    viscoplastic_law_data.add("MELT_TEMPERATURE", 1793.0);
    viscoplastic_law_data.add("TEMPERATURE_SENS", 1.03);
    insert_material(matid_viscoplastic_law,
        Core::Materials::MaterialType::mvl_reformulated_Johnson_Cook, viscoplastic_law_data);

    Core::IO::InputParameterContainer viscoplastic_factor_data;
    viscoplastic_factor_data.add("FIBER_READER_ID", matid_fiber_reader);
    viscoplastic_factor_data.add("TAYLOR_QUINNEY_COEFFICIENT", 0.85);
    viscoplastic_factor_data.add(
        "MATRIX_EXP_CALC_METHOD", Core::LinAlg::MatrixExpCalcMethod::automatic);
    viscoplastic_factor_data.add(
        "MATRIX_EXP_DERIV_CALC_METHOD", Core::LinAlg::GenMatrixExpFirstDerivCalcMethod::automatic);
    viscoplastic_factor_data.add(
        "MATRIX_LOG_CALC_METHOD", Core::LinAlg::MatrixLogCalcMethod::inv_scal_square);
    viscoplastic_factor_data.add("MATRIX_LOG_DERIV_CALC_METHOD",
        Core::LinAlg::GenMatrixLogFirstDerivCalcMethod::pade_part_fract);
    viscoplastic_factor_data.add("MAT_BEHAVIOR", mat_behavior);
    viscoplastic_factor_data.add(
        "TIME_INTEGRATION_HIST_VARS", ViscoplastUtils::TimIntType::logarithmic);
    viscoplastic_factor_data.add("VISCOPLAST_LAW_ID", matid_viscoplastic_law);
    viscoplastic_factor_data.add<std::optional<double>>("YIELD_COND_A", 1.0);
    viscoplastic_factor_data.add<std::optional<double>>("YIELD_COND_B", 2.0);
    viscoplastic_factor_data.add<std::optional<double>>("YIELD_COND_F", 2.5);
    viscoplastic_factor_data.group("LOCAL_SUBSTEPPING").add("USE_SUBSTEPPING", false);
    viscoplastic_factor_data.group("LOCAL_SUBSTEPPING").add("MAX_SUBSTEPPING_HALVE_NUM", 0);
    viscoplastic_factor_data.add("LOCAL_NEWTON",
        ViscoplastUtils::LocalNewtonParams{
            .res_tol = 1.0e-14,
            .incr_tol = 1.0e-14,
            .conv_check = ViscoplastUtils::LocalNewtonConvCheck::residual_and_increment_ratio,
            .diver_cont = ViscoplastUtils::LocalNewtonDiverCont::stop_and_request_step_reduction,
            .max_iter = 100,
            .max_exceedance_fact_res_tol = 1.0e1,
            .max_exceedance_fact_incr_tol = 1.0e1,
        });
    viscoplastic_factor_data.add("ERROR_REGISTRATION_SETTINGS",
        ViscoplastUtils::ErrorRegistrationSettings{.register_plastic_strain_incr_overflow = true,
            .max_plastic_strain_incr = std::exp(30.0),
            .register_plastic_strain_deriv_incr_overflow = false,
            .max_plastic_strain_deriv_incr = std::exp(30.0)});
    viscoplastic_factor_data.add<std::optional<double>>(
        "MAX_PLASTIC_STRAIN_INCR_PER_STEP", std::nullopt);
    viscoplastic_factor_data.add(
        "ADAPTIVE_ESTIMATE_INTERPOLATION", InelasticDefgradFactorsTestUtils::set_up_aei_params(
                                               {.use_adaptive_estimate_interpolation = false}));
    insert_material(matid_viscoplastic_factor,
        Core::Materials::MaterialType::mfi_transv_isotrop_elast_viscoplast,
        viscoplastic_factor_data);

    set_up_multiplicative_split(matid_multiplicative_split, {matid_viscoplastic_factor},
        ref_temperature,
        temperature_coupling == TemperatureCoupling::with_temperature ? 1.0e-5 : 0.0);

    set_up_generic_parameters();
  }

  /// Create a parameter list that carries the temperature, if given, and the correct
  /// differentiation type
  Teuchos::ParameterList create_parameter_list_with_temperature(
      const std::optional<double> temperature)
  {
    Teuchos::ParameterList params;
    if (temperature.has_value()) params.set<double>("temperature", *temperature);
    // only read by evaluate_d_stress_d_scalar()
    params.set<int>("differentiationtype", static_cast<int>(Solid::DifferentiationType::temp));
    return params;
  }

  /// deformation gradient of the given state and material behavior
  Core::LinAlg::Tensor<double, 3, 3> get_deformation_gradient(
      const ViscoplastUtils::MatBehavior mat_behavior, const PlasticState state)
  {
    switch (state)
    {
      case PlasticState::elastic:
        return {{{1.0005, 0.00005, 0.00015}, {0.0002, 1.001, 0.0001}, {0.0003, 0.00025, 0.9985}}};
      case PlasticState::plastic:
      {
        // shear entry such that the equivalent stress is moderately above the yield stress
        const double shear_entry =
            mat_behavior == ViscoplastUtils::MatBehavior::isotropic ? 0.0065 : 0.004;
        return {{{1.0, shear_entry, 0.0005}, {0.0002, 1.0003, 0.0001}, {0.0003, 0.0002, 0.9998}}};
      }
      default:
        FOUR_C_THROW("Unexpected plastic state.");
    }
  }

  /*!
   * Checks the multiplicative split material with the transversely isotropic elastic viscoplastic
   * inelastic factor through its public interface only:
   *
   * - the local Newton iteration only runs in the plastic state
   * - the stiffness tensor equals the central difference of the stress w.r.t. F
   *
   * The history is not updated, i.e., all evaluations start from the initial state.
   */
  class MultiplicativeSplitDefgradElastHyperViscoplastTest
      : public ::testing::TestWithParam<std::tuple<ElasticSummands, ViscoplastUtils::MatBehavior,
            PlasticState, TemperatureCoupling>>
  {
   protected:
    Core::Utils::SingletonOwnerRegistry::ScopeGuard guard_;

    void SetUp() override
    {
      const auto [elastic_summands, mat_behavior, plastic_state, temperature_coupling] = GetParam();
      set_up_materials(elastic_summands, mat_behavior, temperature_coupling);
      multiplicative_split_ =
          create_material<Mat::MultiplicativeSplitDefgradElastHyper>(matid_multiplicative_split);

      plastic_state_ = plastic_state;
      F_ = get_deformation_gradient(mat_behavior, plastic_state);
      if (temperature_coupling == TemperatureCoupling::with_temperature) temperature_ = temperature;
    }

    /// evaluate the multiplicative split material at F and the given temperature
    [[nodiscard]] StressResponse evaluate(
        const Core::LinAlg::Tensor<double, 3, 3>& F, const std::optional<double> temperature) const
    {
      return MultiplicativeSplitDefgradElastHyperTestUtils::evaluate(
          *multiplicative_split_, F, create_parameter_list_with_temperature(temperature), context_);
    }

    const Mat::EvaluationContext<3> context_{.total_time = &time_step_size,
        .time_step_size = &time_step_size,
        .xi = nullptr,
        .ref_coords = nullptr};
    PlasticState plastic_state_{};
    Core::LinAlg::Tensor<double, 3, 3> F_;
    /// temperature in the parameter list, none without temperature coupling
    std::optional<double> temperature_;

    std::shared_ptr<Mat::MultiplicativeSplitDefgradElastHyper> multiplicative_split_;
  };

  TEST_P(MultiplicativeSplitDefgradElastHyperViscoplastTest, LocalNewtonRunsOnlyInPlasticState)
  {
    const auto S = evaluate(F_, temperature_).stress;
    ASSERT_GT(max_abs(S), 0.0) << "the stress vanishes";

    Core::LinAlg::SerialDenseMatrix local_newton_iterations(1, 1);
    multiplicative_split_->evaluate_output_data("local_newton_iters", local_newton_iterations);
    if (plastic_state_ == PlasticState::elastic)
      EXPECT_EQ(local_newton_iterations(0, 0), 0.0);
    else
      EXPECT_GT(local_newton_iterations(0, 0), 0.0);
  }

  TEST_P(MultiplicativeSplitDefgradElastHyperViscoplastTest, CmatEqualsCentralDifference)
  {
    const auto dSdF = compute_stress_deriv_wrt_defgrad(evaluate(F_, temperature_).cmat, F_);

    const auto stress = [&](const Core::LinAlg::Tensor<double, 3, 3>& F)
    { return evaluate(F, temperature_).stress; };
    expect_near_central_difference(
        dSdF, Core::Utils::evaluate_derivative_central_differences(stress, F_, 1.0e-6));
  }

  TEST_P(MultiplicativeSplitDefgradElastHyperViscoplastTest, PlasticInterfaceGivesTheMandelStress)
  {
    const auto S = evaluate(F_, temperature_).stress;
    const Mat::Trait::Plastic& plastic = *multiplicative_split_;

    // tr M = tr(C_e S_theta) = tr(C S) for any plastic deformation
    const Core::LinAlg::SymmetricTensor<double, 3, 3> C =
        Core::LinAlg::assume_symmetry(Core::LinAlg::transpose(F_) * F_);
    const double mean_stress = Core::LinAlg::ddot(C, S) / 3.0;
    ASSERT_GT(std::abs(mean_stress), 0.0);
    EXPECT_NEAR(plastic.mean_stress(0), mean_stress, 1.0e-10 * std::abs(mean_stress));

    // for isotropic elasticity, M is symmetric and has the invariants of the Kirchhoff stress,
    // i.e., its von Mises equivalent is the one of the Kirchhoff stress
    const auto [elastic_summands, mat_behavior, plastic_state, temperature_coupling] = GetParam();
    if (elastic_summands == ElasticSummands::coup_neo_hooke_transv_iso ||
        mat_behavior != ViscoplastUtils::MatBehavior::isotropic)
      return;
    const Core::LinAlg::SymmetricTensor<double, 3, 3> tau =
        Core::LinAlg::assume_symmetry(F_ * S * Core::LinAlg::transpose(F_));
    const Core::LinAlg::SymmetricTensor<double, 3, 3> deviatoric_tau =
        tau -
        Core::LinAlg::trace(tau) / 3.0 * Core::LinAlg::TensorGenerators::identity<double, 3, 3>;
    const double von_mises = std::sqrt(1.5 * Core::LinAlg::ddot(deviatoric_tau, deviatoric_tau));
    EXPECT_NEAR(plastic.equivalent_stress(0), von_mises, 1.0e-10 * von_mises);
  }

  INSTANTIATE_TEST_SUITE_P(ElasticSummandsMatBehaviorsAndStates,
      MultiplicativeSplitDefgradElastHyperViscoplastTest,
      ::testing::Combine(::testing::ValuesIn(EnumTools::enum_values<ElasticSummands>()),
          ::testing::ValuesIn(EnumTools::enum_values<ViscoplastUtils::MatBehavior>()),
          ::testing::ValuesIn(EnumTools::enum_values<PlasticState>()),
          ::testing::ValuesIn(EnumTools::enum_values<TemperatureCoupling>())));

  /*!
   * The same setup, instantiated with temperature coupling only. Checks additionally:
   *
   * - the derivative of the stress w.r.t. the temperature equals its central difference
   * - the derivatives of the dissipation (Taylor-Quinney) and of its partial temperature
   *   derivative w.r.t. C and T equal their central differences
   */
  class MultiplicativeSplitDefgradElastHyperViscoplastWithTemperatureTest
      : public MultiplicativeSplitDefgradElastHyperViscoplastTest
  {
  };

  TEST_P(MultiplicativeSplitDefgradElastHyperViscoplastWithTemperatureTest,
      DStressDTemperatureEqualsCentralDifference)
  {
    const auto dSdT = multiplicative_split_->evaluate_d_stress_d_scalar(F_, green_lagrange(F_),
        create_parameter_list_with_temperature(temperature_), context_, gp, ele_gid);

    const auto stress = [&](const double T) { return evaluate(F_, T).stress; };
    expect_near_central_difference(
        dSdT, Core::Utils::evaluate_derivative_central_differences(stress, *temperature_, 1.0e-3));
  }

  TEST_P(MultiplicativeSplitDefgradElastHyperViscoplastWithTemperatureTest,
      DissipationDerivativesEqualCentralDifference)
  {
    const auto dissipation = [&](const Core::LinAlg::Tensor<double, 3, 3>& F, const double T)
    {
      return multiplicative_split_->evaluate_internal_dissipation(
          T, Mat::DeformationState(green_lagrange(F), F), context_, gp, ele_gid);
    };

    // checks the derivatives w.r.t. F and T of the quantity Q selected from the dissipation
    // against their central differences
    const auto expect_derivatives_equal_central_difference = [&](const auto& select)
    {
      const auto Q = select(dissipation(F_, *temperature_));

      // analytic: dQ/dF_kl = dQ/dE_mn dE_mn/dF_kl = F_km dQ/dE_ml
      const Core::LinAlg::Tensor<double, 3, 3> dQ_dF =
          Core::LinAlg::einsum<"km", "ml">(F_, Q.derivative_wrt_strain);

      // the dissipation is strongly nonlinear, a small step keeps the truncation error low
      const auto Q_of_F = [&](const Core::LinAlg::Tensor<double, 3, 3>& F)
      { return select(dissipation(F, *temperature_)).value; };
      const auto dQ_dF_cd =
          Core::Utils::evaluate_derivative_central_differences(Q_of_F, F_, 1.0e-7);

      const auto Q_of_T = [&](const double T) { return select(dissipation(F_, T)).value; };
      const double dQ_dT_cd =
          Core::Utils::evaluate_derivative_central_differences(Q_of_T, *temperature_, 1.0e-3);

      // without plastic flow, the dissipation and its derivatives vanish
      if (plastic_state_ == PlasticState::elastic)
      {
        FOUR_C_EXPECT_NEAR(dQ_dF, dQ_dF_cd, 1.0e-12);
        EXPECT_NEAR(Q.derivative_wrt_temperature, dQ_dT_cd, 1.0e-12);
      }
      else
      {
        expect_near_central_difference(dQ_dF, dQ_dF_cd);
        expect_near_central_difference(Q.derivative_wrt_temperature, dQ_dT_cd);
      }
    };

    {
      SCOPED_TRACE("dissipation");
      expect_derivatives_equal_central_difference(
          [](const Mat::InternalDissipation& D_int) { return D_int; });
    }
    {
      SCOPED_TRACE("partial temperature derivative of the dissipation");
      expect_derivatives_equal_central_difference([](const Mat::InternalDissipation& D_int)
          { return D_int.partial_derivative_wrt_temperature; });
    }
  }

  /// thermoelastic part T stm : dE/dt of the mechanical heat source and its derivatives, i.e., the
  /// heat source at the given strain rate minus the heat source at vanishing strain rate
  Mat::ThermoMechanicalHeatSource<3> evaluate_thermoelastic_heat_source(
      Mat::Trait::ThermoSolid& material, const Core::LinAlg::Tensor<double, 3, 3>& F,
      const double T, const Core::LinAlg::SymmetricTensor<double, 3, 3>& strain_rate,
      const Mat::EvaluationContext<3>& context)
  {
    const auto heat_source = [&](const Core::LinAlg::SymmetricTensor<double, 3, 3>& rate)
    {
      return material.evaluate_mechanical_heat_source(
          T, Mat::DeformationState(green_lagrange(F), F), rate, context, gp, ele_gid);
    };
    const Mat::ThermoMechanicalHeatSource<3> Q = heat_source(strain_rate);
    const Mat::ThermoMechanicalHeatSource<3> Q_without_rate = heat_source({});
    return {.value = Q.value - Q_without_rate.value,
        .derivative_wrt_temperature =
            Q.derivative_wrt_temperature - Q_without_rate.derivative_wrt_temperature,
        .derivative_wrt_strain = Q.derivative_wrt_strain - Q_without_rate.derivative_wrt_strain,
        // only the thermoelastic heating depends on the strain rate
        .derivative_wrt_strain_rate = Q.derivative_wrt_strain_rate};
  }

  const Core::LinAlg::SymmetricTensor<double, 3, 3> strain_rate = Core::LinAlg::assume_symmetry(
      Core::LinAlg::Tensor<double, 3, 3>{{{1.0, 0.2, 0.1}, {0.2, -0.5, 0.3}, {0.1, 0.3, 0.8}}});

  TEST_P(MultiplicativeSplitDefgradElastHyperViscoplastWithTemperatureTest,
      ThermoelasticHeatSourceEqualsTemperatureTimesStressTemperatureModulus)
  {
    const Mat::ThermoMechanicalHeatSource<3> Q_te = evaluate_thermoelastic_heat_source(
        *multiplicative_split_, F_, *temperature_, strain_rate, context_);
    const Core::LinAlg::SymmetricTensor<double, 3, 3> stm =
        Q_te.derivative_wrt_strain_rate / *temperature_;

    ASSERT_GT(max_abs(stm), 0.0) << "the stress-temperature modulus vanishes";
    EXPECT_NEAR(Q_te.value, *temperature_ * Core::LinAlg::ddot(stm, strain_rate),
        1.0e-12 * std::abs(Q_te.value));

    // without plastic flow, the inelastic deformation gradient does not change and the
    // stress-temperature modulus is the derivative of the stress w.r.t. temperature
    if (plastic_state_ == PlasticState::elastic)
    {
      const auto stress = [&](const double T) { return evaluate(F_, T).stress; };
      expect_near_central_difference(
          stm, Core::Utils::evaluate_derivative_central_differences(stress, *temperature_, 1.0e-3));
    }
  }

  TEST_P(MultiplicativeSplitDefgradElastHyperViscoplastWithTemperatureTest,
      ThermoelasticHeatSourceDerivativesEqualCentralDifference)
  {
    const auto thermoelastic_heat_source =
        [&](const Core::LinAlg::Tensor<double, 3, 3>& F, const double T)
    {
      return evaluate_thermoelastic_heat_source(
          *multiplicative_split_, F, T, strain_rate, context_);
    };
    const Mat::ThermoMechanicalHeatSource<3> Q_te = thermoelastic_heat_source(F_, *temperature_);

    // analytic: dQ_te/dF_kl = dQ_te/dE_mn dE_mn/dF_kl = F_km dQ_te/dE_ml (at fixed strain rate)
    const Core::LinAlg::Tensor<double, 3, 3> dQ_te_dF =
        Core::LinAlg::einsum<"km", "ml">(F_, Q_te.derivative_wrt_strain);

    const auto Q_te_of_F = [&](const Core::LinAlg::Tensor<double, 3, 3>& F)
    { return thermoelastic_heat_source(F, *temperature_).value; };
    const auto dQ_te_dF_cd =
        Core::Utils::evaluate_derivative_central_differences(Q_te_of_F, F_, 1.0e-7);

    const auto Q_te_of_T = [&](const double T) { return thermoelastic_heat_source(F_, T).value; };
    expect_near_central_difference(Q_te.derivative_wrt_temperature,
        Core::Utils::evaluate_derivative_central_differences(Q_te_of_T, *temperature_, 1.0e-3));

    // without plastic flow, the stress-temperature modulus does not depend on the deformation
    if (plastic_state_ == PlasticState::elastic)
      FOUR_C_EXPECT_NEAR(dQ_te_dF, dQ_te_dF_cd, 1.0e-12);
    else
      expect_near_central_difference(dQ_te_dF, dQ_te_dF_cd);
  }

  INSTANTIATE_TEST_SUITE_P(ElasticSummandsMatBehaviorsAndStates,
      MultiplicativeSplitDefgradElastHyperViscoplastWithTemperatureTest,
      ::testing::Combine(::testing::ValuesIn(EnumTools::enum_values<ElasticSummands>()),
          ::testing::ValuesIn(EnumTools::enum_values<ViscoplastUtils::MatBehavior>()),
          ::testing::ValuesIn(EnumTools::enum_values<PlasticState>()),
          ::testing::Values(TemperatureCoupling::with_temperature)));
}  // namespace
