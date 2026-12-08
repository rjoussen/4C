// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_mat_ductile_damage.hpp"

#include "4C_global_data.hpp"
#include "4C_io_input_parameter_container.templates.hpp"
#include "4C_linalg_serialdensematrix.hpp"
#include "4C_linalg_symmetric_tensor.hpp"
#include "4C_linalg_symmetric_tensor_eigen.hpp"
#include "4C_linalg_tensor.hpp"
#include "4C_linalg_tensor_generators.hpp"
#include "4C_linalg_utils_densematrix_funct.hpp"
#include "4C_mat_inelastic_defgrad_factors_service.hpp"
#include "4C_mat_material_factory.hpp"
#include "4C_mat_multiplicative_split_defgrad_elasthyper.hpp"
#include "4C_mat_par_bundle.hpp"
#include "4C_mat_trait_plastic.hpp"
#include "4C_solid_ele_fibers.hpp"
#include "4C_ssi_input.hpp"
#include "4C_unittest_utils_assertions_test.hpp"
#include "4C_utils_singleton_owner.hpp"

#include <Teuchos_ParameterList.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace
{
  using namespace FourC;
  namespace ViscoplastUtils = Mat::InelasticDefgradTransvIsotropElastViscoplastUtils;

  constexpr int matid_coup_neo_hooke = 1;
  constexpr int matid_elast_hyper = 2;
  constexpr int matid_structural_tensor_strategy = 3;
  constexpr int matid_fiber_reader = 4;
  constexpr int matid_viscoplastic_law = 5;
  //! each multiplicative split needs its own viscoplastic factor, since a factor takes the thermal
  //! expansion of the first multiplicative split that refers to it
  constexpr int matid_viscoplastic_factor = 6;
  constexpr int matid_second_viscoplastic_factor = 7;
  //! isotropic viscoplastic multiplicative split, without and with thermal expansion
  constexpr int matid_plastic = 8;
  constexpr int matid_thermally_expanding_plastic = 9;
  constexpr int matid_damage = 10;

  //! Parameters of the Johnson-Cook fracture strain, constant d1 by default
  struct FractureStrain
  {
    double d1;
    double d2 = 0.0;
    double d3 = 0.0;
    double d4 = 0.0;
    double reference_strain_rate = 1.0;
    double d5 = 0.0;
    std::optional<double> reference_temperature = std::nullopt;
    std::optional<double> melting_temperature = std::nullopt;
  };

  struct StressResponse
  {
    Core::LinAlg::SymmetricTensor<double, 3, 3> stress;
    Core::LinAlg::SymmetricTensor<double, 3, 3, 3, 3> cmat;
  };

  void insert_material(const int matid, const Core::Materials::MaterialType type,
      const Core::IO::InputParameterContainer& data)
  {
    Global::Problem::instance()->materials()->insert(matid, Mat::make_parameter(matid, type, data));
  }

  //! Set up a material with a single Gauss point and the element fiber of the fiber reader
  template <typename Material>
  std::shared_ptr<Material> create_material(const int matid)
  {
    auto material = std::dynamic_pointer_cast<Material>(Mat::factory(matid));
    Discret::Elements::Fibers fibers;
    fibers.element_fibers.push_back(Core::LinAlg::Tensor<double, 3>{{1.0, 0.0, 0.0}});
    material->setup(1, fibers, std::nullopt);
    return material;
  }

  //! Set up an isotropic viscoplastic factor (reformulated Johnson-Cook law) with id @p matid
  void set_up_viscoplastic_factor(const int matid)
  {
    Core::IO::InputParameterContainer data;
    data.add("FIBER_READER_ID", matid_fiber_reader);
    data.add("TAYLOR_QUINNEY_COEFFICIENT", 0.9);
    data.add("MATRIX_EXP_CALC_METHOD", Core::LinAlg::MatrixExpCalcMethod::automatic);
    data.add(
        "MATRIX_EXP_DERIV_CALC_METHOD", Core::LinAlg::GenMatrixExpFirstDerivCalcMethod::automatic);
    data.add("MATRIX_LOG_CALC_METHOD", Core::LinAlg::MatrixLogCalcMethod::inv_scal_square);
    data.add("MATRIX_LOG_DERIV_CALC_METHOD",
        Core::LinAlg::GenMatrixLogFirstDerivCalcMethod::pade_part_fract);
    data.add("MAT_BEHAVIOR", ViscoplastUtils::MatBehavior::isotropic);
    data.add("TIME_INTEGRATION_HIST_VARS", ViscoplastUtils::TimIntType::logarithmic);
    data.add("VISCOPLAST_LAW_ID", matid_viscoplastic_law);
    data.add<std::optional<double>>("YIELD_COND_A", std::nullopt);
    data.add<std::optional<double>>("YIELD_COND_B", std::nullopt);
    data.add<std::optional<double>>("YIELD_COND_F", std::nullopt);
    data.group("LOCAL_SUBSTEPPING").add("USE_SUBSTEPPING", false);
    data.group("LOCAL_SUBSTEPPING").add("MAX_SUBSTEPPING_HALVE_NUM", 0);
    data.add("LOCAL_NEWTON",
        ViscoplastUtils::LocalNewtonParams{
            .res_tol = 1.0e-12,
            .incr_tol = 1.0e-12,
            .conv_check = ViscoplastUtils::LocalNewtonConvCheck::residual_and_increment_ratio,
            .diver_cont = ViscoplastUtils::LocalNewtonDiverCont::stop_and_request_step_reduction,
            .max_iter = 100,
            .max_exceedance_fact_res_tol = 1.0e1,
            .max_exceedance_fact_incr_tol = 1.0e1,
        });
    data.add("ERROR_REGISTRATION_SETTINGS",
        ViscoplastUtils::ErrorRegistrationSettings{.register_plastic_strain_incr_overflow = true,
            .max_plastic_strain_incr = std::exp(30.0),
            .register_plastic_strain_deriv_incr_overflow = false,
            .max_plastic_strain_deriv_incr = std::exp(30.0)});
    data.add<std::optional<double>>("MAX_PLASTIC_STRAIN_INCR_PER_STEP", std::nullopt);
    data.add("ADAPTIVE_ESTIMATE_INTERPOLATION",
        ViscoplastUtils::AdaptiveEstimateInterpolation::AEIParams{
            .use_adaptive_estimate_interpolation = false});
    insert_material(matid, Core::Materials::mfi_transv_isotrop_elast_viscoplast, data);
  }

  //! Set up a viscoplastic multiplicative split with id @p matid
  void set_up_multiplicative_split(const int matid, const int viscoplastic_factor_matid,
      const double ref_temperature, const double thermal_expansion_coefficient)
  {
    Core::IO::InputParameterContainer data;
    data.add("MATID_ELAST", matid_elast_hyper);
    data.add("NUMFACINEL", 1);
    data.add("INELDEFGRADFACIDS", std::vector<int>{viscoplastic_factor_matid});
    data.add("REF_TEMPERATURE", ref_temperature);
    data.add("THERMAL_EXPANSION_COEFFICIENT", thermal_expansion_coefficient);
    insert_material(matid, Core::Materials::m_multiplicative_split_defgrad_elasthyper, data);
  }

  class DuctileDamageTest : public ::testing::Test
  {
   protected:
    DuctileDamageTest()
    {
      Global::Problem::instance()->materials()->set_read_from_problem(0);

      // elastic part: coupled Neo-Hooke
      Core::IO::InputParameterContainer coup_neo_hooke_data;
      coup_neo_hooke_data.add("YOUNG", 2.0e5);
      coup_neo_hooke_data.add("NUE", 0.29);
      insert_material(matid_coup_neo_hooke, Core::Materials::mes_coupneohooke, coup_neo_hooke_data);
      Core::IO::InputParameterContainer elast_hyper_data;
      elast_hyper_data.add("NUMMAT", 1);
      elast_hyper_data.add("MATIDS", std::vector<int>{matid_coup_neo_hooke});
      elast_hyper_data.add("DENS", 1.0);
      elast_hyper_data.add("POLYCONVEX", 0);
      insert_material(matid_elast_hyper, Core::Materials::m_elasthyper, elast_hyper_data);

      // fiber reader of the viscoplastic factor, required also for isotropic plasticity
      Core::IO::InputParameterContainer structural_tensor_strategy_data;
      structural_tensor_strategy_data.add<std::string>("STRATEGY", "Standard");
      structural_tensor_strategy_data.add<std::string>("DISTR", "none");
      structural_tensor_strategy_data.add("C1", 1.0);
      structural_tensor_strategy_data.add("C2", 0.0);
      structural_tensor_strategy_data.add("C3", 0.0);
      structural_tensor_strategy_data.add("C4", 1.0e16);
      insert_material(matid_structural_tensor_strategy,
          Core::Materials::mes_structuraltensorstratgy, structural_tensor_strategy_data);
      Core::IO::InputParameterContainer fiber_reader_data;
      fiber_reader_data.add("ALPHA", 1.0);
      fiber_reader_data.add("BETA", 1.0);
      fiber_reader_data.add("GAMMA", 1.0);
      fiber_reader_data.add("ANGLE", 0.0);
      fiber_reader_data.add("STR_TENS_ID", matid_structural_tensor_strategy);
      fiber_reader_data.add("FIBER", 1);
      fiber_reader_data.add("INIT", 1);
      insert_material(
          matid_fiber_reader, Core::Materials::mes_couptransverselyisotropic, fiber_reader_data);

      Core::IO::InputParameterContainer viscoplastic_law_data;
      viscoplastic_law_data.add("STRAIN_RATE_PREFAC", 1.0);
      viscoplastic_law_data.add("STRAIN_RATE_EXP_FAC", 0.014);
      viscoplastic_law_data.add("INIT_YIELD_STRENGTH", 792.0);
      viscoplastic_law_data.add("ISOTROP_HARDEN_PREFAC", 510.0);
      viscoplastic_law_data.add("ISOTROP_HARDEN_EXP", 0.26);
      viscoplastic_law_data.add("REF_TEMPERATURE", temperature_);
      viscoplastic_law_data.add("MELT_TEMPERATURE", 1793.0);
      viscoplastic_law_data.add("TEMPERATURE_SENS", 1.03);
      insert_material(matid_viscoplastic_law, Core::Materials::mvl_reformulated_Johnson_Cook,
          viscoplastic_law_data);

      set_up_viscoplastic_factor(matid_viscoplastic_factor);
      set_up_viscoplastic_factor(matid_second_viscoplastic_factor);
      set_up_multiplicative_split(matid_plastic, matid_viscoplastic_factor, temperature_, 0.0);
      set_up_multiplicative_split(matid_thermally_expanding_plastic,
          matid_second_viscoplastic_factor, temperature_, 1.0e-5);

      // parameters read in the setup of the multiplicative split
      auto parameter_list = std::make_shared<Teuchos::ParameterList>();
      parameter_list->sublist("STRUCTURAL DYNAMIC", false).set("MASSLIN", Solid::MassLin::ml_none);
      parameter_list->sublist("SSI CONTROL")
          .set("COUPALGO", SSI::SolutionSchemeOverFields::ssi_IterStagg);
      Global::Problem::instance()->set_parameter_list(parameter_list);
    }

    static std::shared_ptr<Mat::DuctileDamage> create_ductile_damage(
        const FractureStrain& fracture_strain, const int wrapped_matid = matid_plastic)
    {
      Core::IO::InputParameterContainer data;
      data.add("MATID", wrapped_matid);
      data.add("D1", fracture_strain.d1);
      data.add("D2", fracture_strain.d2);
      data.add("D3", fracture_strain.d3);
      data.add("D4", fracture_strain.d4);
      data.add("REFERENCE_STRAIN_RATE", fracture_strain.reference_strain_rate);
      data.add("D5", fracture_strain.d5);
      data.add("REFERENCE_TEMPERATURE", fracture_strain.reference_temperature);
      data.add("MELTING_TEMPERATURE", fracture_strain.melting_temperature);
      insert_material(matid_damage, Core::Materials::m_ductile_damage, data);
      return create_material<Mat::DuctileDamage>(matid_damage);
    }

    //! The wrapped plastic material on its own
    static std::shared_ptr<Mat::MultiplicativeSplitDefgradElastHyper> create_plastic_material()
    {
      return create_material<Mat::MultiplicativeSplitDefgradElastHyper>(matid_plastic);
    }

    //! The stretch tensor of a Green-Lagrange strain, i.e., a deformation gradient without rotation
    static Core::LinAlg::Tensor<double, 3, 3> stretch(
        const Core::LinAlg::SymmetricTensor<double, 3, 3>& glstrain)
    {
      const auto [eigenvalues, eigenvectors] = Core::LinAlg::eig(
          2.0 * glstrain + Core::LinAlg::TensorGenerators::identity<double, 3, 3>);
      Core::LinAlg::Tensor<double, 3, 3> stretch{};
      for (int k = 0; k < 3; ++k)
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j)
            stretch(i, j) += std::sqrt(eigenvalues[k]) * eigenvectors(i, k) * eigenvectors(j, k);
      return stretch;
    }

    //! Green-Lagrange strain of a uniaxial strain in x-direction with some shear
    static Core::LinAlg::SymmetricTensor<double, 3, 3> glstrain(const double strain)
    {
      Core::LinAlg::SymmetricTensor<double, 3, 3> glstrain{};
      glstrain(0, 0) = strain;
      glstrain(0, 1) = 0.2 * strain;
      return glstrain;
    }

    StressResponse evaluate(Mat::So3Material& material, const double strain,
        const std::optional<double> temperature = std::nullopt) const
    {
      Teuchos::ParameterList params;
      params.set("temperature", temperature.value_or(temperature_));
      const Mat::EvaluationContext<3> context{.total_time = &time_step_size_,
          .time_step_size = &time_step_size_,
          .xi = nullptr,
          .ref_coords = nullptr};
      const Core::LinAlg::SymmetricTensor<double, 3, 3> strain_tensor = glstrain(strain);
      const Core::LinAlg::Tensor<double, 3, 3> defgrad = stretch(strain_tensor);
      StressResponse response{};
      material.evaluate(
          &defgrad, strain_tensor, params, context, response.stress, response.cmat, 0, 0);
      return response;
    }

    //! Number of load steps from the strain @p from to @p to, such that the strain increment of a
    //! step is small enough for the local Newton scheme of the viscoplastic material
    static int number_of_steps(const double from, const double to)
    {
      constexpr double max_strain_increment = 5.0e-4;
      return std::max(1, static_cast<int>(std::ceil((to - from) / max_strain_increment - 1.0e-12)));
    }

    //! Load from the strain @p from to @p to in steps and accept each step
    void load(Mat::So3Material& material, const double to, const double from = 0.0,
        const std::optional<double> temperature = std::nullopt) const
    {
      const int steps = number_of_steps(from, to);
      for (int step = 1; step <= steps; ++step)
      {
        (void)evaluate(material, from + (to - from) * step / steps, temperature);
        material.update();
      }
    }

    //! Load the plastic material like load() and return its plastic strain at the end
    double load_plastic_material(
        Mat::MultiplicativeSplitDefgradElastHyper& material, const double to) const
    {
      const int steps = number_of_steps(0.0, to);
      load(material, to * (steps - 1) / steps);
      (void)evaluate(material, to);
      const double plastic_strain = material.equivalent_plastic_strain(0);
      material.update();
      return plastic_strain;
    }

    static double output(const Mat::So3Material& material, const std::string& name)
    {
      Core::LinAlg::SerialDenseMatrix data(1, 1);
      EXPECT_TRUE(material.evaluate_output_data(name, data));
      return data(0, 0);
    }

    const double temperature_ = 293.0;
    //! small time step, such that the overstress of the viscoplastic material stays small
    double time_step_size_ = 1.0e-6;

    Core::Utils::SingletonOwnerRegistry::ScopeGuard guard_;
  };

  TEST_F(DuctileDamageTest, StressIsTheOneOfTheWrappedMaterial)
  {
    auto material = create_ductile_damage({.d1 = 0.005});
    auto plastic = create_plastic_material();

    load(*material, 0.03);
    load(*plastic, 0.03);
    const StressResponse damaged = evaluate(*material, 0.0305);
    const StressResponse wrapped = evaluate(*plastic, 0.0305);

    ASSERT_TRUE(material->is_initiated(0));
    FOUR_C_EXPECT_NEAR(damaged.stress, wrapped.stress, 1e-10);
    FOUR_C_EXPECT_NEAR(damaged.cmat, wrapped.cmat, 1e-6);
  }

  TEST_F(DuctileDamageTest, IndicatorIsThePlasticStrainOverAConstantFractureStrain)
  {
    const double fracture_strain = 0.02;
    auto material = create_ductile_damage({.d1 = fracture_strain});
    auto plastic = create_plastic_material();

    load(*material, 0.015);
    const double plastic_strain = load_plastic_material(*plastic, 0.015);
    ASSERT_GT(plastic_strain, 0.0);

    EXPECT_NEAR(material->initiation_indicator(0), plastic_strain / fracture_strain, 1e-12);
    EXPECT_NEAR(output(*material, "initiation_indicator"), plastic_strain / fracture_strain, 1e-12);
    EXPECT_EQ(output(*material, "fracture_strain"), fracture_strain);
  }

  TEST_F(DuctileDamageTest, InitiatesAtTheFractureStrain)
  {
    auto material = create_ductile_damage({.d1 = 0.005});

    // elastic loading does not change the indicator
    load(*material, 0.002);
    EXPECT_EQ(material->initiation_indicator(0), 0.0);

    // early plastic loading: the indicator grows
    load(*material, 0.008, 0.002);
    EXPECT_GT(material->initiation_indicator(0), 0.0);
    EXPECT_FALSE(material->is_initiated(0));

    // well beyond the fracture strain
    load(*material, 0.03, 0.008);
    EXPECT_TRUE(material->is_initiated(0));
  }

  TEST_F(DuctileDamageTest, FractureStrainDependsOnTheTriaxiality)
  {
    const FractureStrain parameters{.d1 = 0.05, .d2 = 0.5, .d3 = -1.5};
    auto material = create_ductile_damage(parameters);

    load(*material, 0.01);
    ASSERT_GT(material->initiation_indicator(0), 0.0);

    // the strain is uniaxial, i.e., the stress is more triaxial than in a uniaxial tension test
    const double triaxiality = output(*material, "stress_triaxiality");
    EXPECT_GT(triaxiality, 1.0 / 3.0);
    EXPECT_NEAR(output(*material, "fracture_strain"),
        parameters.d1 + parameters.d2 * std::exp(parameters.d3 * triaxiality), 1e-12);
  }

  TEST_F(DuctileDamageTest, TriaxialityOfVonMisesPlasticityIsTheOneOfTheCauchyStress)
  {
    auto material = create_ductile_damage({.d1 = 0.5}, matid_thermally_expanding_plastic);

    // with a temperature different from the reference temperature, i.e., with thermal stress
    const double temperature = temperature_ + 100.0;
    const double strain = 0.01;
    load(*material, strain - 5.0e-4, 0.0, temperature);
    const Core::LinAlg::SymmetricTensor<double, 3, 3> stress =
        evaluate(*material, strain, temperature).stress;
    material->update();
    ASSERT_GT(material->initiation_indicator(0), 0.0);

    const Core::LinAlg::Tensor<double, 3, 3> defgrad = stretch(glstrain(strain));
    const Core::LinAlg::SymmetricTensor<double, 3, 3> cauchy_stress =
        Core::LinAlg::assume_symmetry(defgrad * stress * Core::LinAlg::transpose(defgrad)) /
        Core::LinAlg::det(defgrad);
    const double mean_stress = Core::LinAlg::trace(cauchy_stress) / 3.0;
    const Core::LinAlg::SymmetricTensor<double, 3, 3> deviatoric_stress =
        cauchy_stress - mean_stress * Core::LinAlg::TensorGenerators::identity<double, 3, 3>;
    const double von_mises =
        std::sqrt(1.5 * Core::LinAlg::ddot(deviatoric_stress, deviatoric_stress));

    EXPECT_NEAR(output(*material, "stress_triaxiality"), mean_stress / von_mises, 1e-10);
  }

  TEST_F(DuctileDamageTest, FractureStrainIsOnlyEvaluatedWithPlasticFlow)
  {
    // the fracture strain is negative for every triaxiality, which only matters for plastic flow
    auto material = create_ductile_damage({.d1 = -0.1});

    load(*material, 0.002);
    EXPECT_EQ(material->initiation_indicator(0), 0.0);

    FOUR_C_EXPECT_THROW_WITH_MESSAGE(
        load(*material, 0.01, 0.002), Core::Exception, "is not positive");
  }

  TEST_F(DuctileDamageTest, FractureStrainGrowsWithThePlasticStrainRate)
  {
    const double d1 = 0.5;
    const double d4 = 0.2;
    const double reference_strain_rate = 1.0;
    auto material =
        create_ductile_damage({.d1 = d1, .d4 = d4, .reference_strain_rate = reference_strain_rate});

    // in the last step, the plastic strain rate is the increment of the indicator times the
    // fracture strain over the time step size
    load(*material, 0.0095);
    const double converged_indicator = material->initiation_indicator(0);
    load(*material, 0.01, 0.0095);
    const double fracture_strain = output(*material, "fracture_strain");
    const double plastic_strain_rate = (material->initiation_indicator(0) - converged_indicator) *
                                       fracture_strain / time_step_size_;
    ASSERT_GT(plastic_strain_rate, reference_strain_rate);

    EXPECT_NEAR(fracture_strain,
        d1 * (1.0 + d4 * std::log(plastic_strain_rate / reference_strain_rate)), 1e-10);
  }

  TEST_F(DuctileDamageTest, FractureStrainIsConstantBelowTheReferenceStrainRate)
  {
    const double d1 = 0.5;
    auto material = create_ductile_damage({.d1 = d1, .d4 = 0.2, .reference_strain_rate = 1.0e12});

    load(*material, 0.01);
    ASSERT_GT(material->initiation_indicator(0), 0.0);
    EXPECT_EQ(output(*material, "fracture_strain"), d1);
  }

  TEST_F(DuctileDamageTest, FractureStrainChangesWithTheTemperature)
  {
    const double d1 = 0.5;
    const double d5 = 1.0;
    auto material = create_ductile_damage({.d1 = d1,
        .d5 = d5,
        .reference_temperature = temperature_,
        .melting_temperature = temperature_ + 1000.0});

    // at half the melting temperature
    load(*material, 0.01, 0.0, temperature_ + 500.0);
    ASSERT_GT(material->initiation_indicator(0), 0.0);
    EXPECT_NEAR(output(*material, "fracture_strain"), d1 * (1.0 + 0.5 * d5), 1e-12);
  }

  TEST_F(DuctileDamageTest, ResetStepRestoresTheConvergedIndicator)
  {
    auto material = create_ductile_damage({.d1 = 0.02});
    load(*material, 0.01);
    const double converged = material->initiation_indicator(0);

    (void)evaluate(*material, 0.0105);
    ASSERT_GT(material->initiation_indicator(0), converged);
    material->reset_step();
    EXPECT_EQ(material->initiation_indicator(0), converged);
  }

  TEST_F(DuctileDamageTest, TemperatureDependenceNeedsTheTemperatures)
  {
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(create_ductile_damage({.d1 = 0.5, .d5 = 1.0}), Core::Exception,
        "needs REFERENCE_TEMPERATURE and MELTING_TEMPERATURE");
  }

  TEST_F(DuctileDamageTest, NeedsAPlasticMaterial)
  {
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(create_ductile_damage({.d1 = 0.1}, matid_elast_hyper),
        Core::Exception, "no plastic material");
  }
}  // namespace
