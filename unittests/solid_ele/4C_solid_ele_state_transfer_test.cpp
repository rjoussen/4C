// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_fem_condition.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_global_data.hpp"
#include "4C_io_gridgenerator.hpp"
#include "4C_io_input_parameter_container.templates.hpp"
#include "4C_io_pstream.hpp"
#include "4C_linalg_serialdensevector.hpp"
#include "4C_linalg_vector.hpp"
#include "4C_mat_material_factory.hpp"
#include "4C_mat_par_bundle.hpp"
#include "4C_material_parameter_base.hpp"
#include "4C_solid_ele.hpp"
#include "4C_solid_ele_calc_lib_integration.hpp"
#include "4C_structure_new_input.hpp"
#include "4C_utils_singleton_owner.hpp"

namespace
{
  using namespace FourC;
  using Mat::HistoryTransfer::PositiveDeterminantTensor;

  //! a single hex8 element on the unit cube, deformed homogeneously by a tensor G
  class SolidStateTransferTest : public ::testing::Test
  {
   protected:
    void SetUp() override
    {
      Core::IO::InputParameterContainer stvenant;
      stvenant.add("YOUNG", 1.0);
      stvenant.add("NUE", 0.3);
      stvenant.add("DENS", 1.0);
      Global::Problem::instance()->materials()->insert(
          1, Mat::make_parameter(1, Core::Materials::MaterialType::m_stvenant, stvenant));

      comm_ = MPI_COMM_WORLD;
      Core::IO::cout.setup(false, false, false, Core::IO::standard, comm_, 0, 0, "dummyFilePrefix");
      discretization_ = std::make_shared<Core::FE::Discretization>("dummy", comm_, 3);

      Core::IO::GridGenerator::RectangularCuboidInputs inputs{};
      inputs.bottom_corner_point_ = {0.0, 0.0, 0.0};
      inputs.top_corner_point_ = {1.0, 1.0, 1.0};
      inputs.interval_ = {1, 1, 1};
      inputs.node_gid_of_first_new_node_ = 0;
      inputs.elementtype_ = "SOLID";
      inputs.cell_type = Core::FE::CellType::hex8;
      inputs.element_arguments.add("MAT", 1);
      inputs.element_arguments.add("KINEM", Solid::KinemType::nonlinearTotLag);
      inputs.element_arguments.add("INTEGRATION",
          Discret::Elements::make_default_solid_integration_rules<Core::FE::CellType::hex8>());
      Core::IO::GridGenerator::create_rectangular_cuboid_discretization(
          *discretization_, inputs, true);
      discretization_->fill_complete({.assign_degrees_of_freedom = true,
          .init_elements = false,
          .do_boundary_conditions = false});

      // displacements u = (G - I) X
      displacements_ =
          std::make_shared<Core::LinAlg::Vector<double>>(*discretization_->dof_row_map(), true);
      for (const auto& node : discretization_->my_row_node_range())
      {
        for (int i = 0; i < 3; ++i)
        {
          double u = -node.x()[i];
          for (int j = 0; j < 3; ++j) u += G_(i, j) * node.x()[j];
          displacements_->replace_global_value(discretization_->dof(node.user_node(), i), u);
        }
      }
      discretization_->set_state("displacement", *displacements_);
    }

    void TearDown() override { Core::IO::cout.close(); }

    [[nodiscard]] Discret::Elements::Solid<3>& element() const
    {
      return dynamic_cast<Discret::Elements::Solid<3>&>(*discretization_->l_row_element(0));
    }

    //! nodal forces of the unit body force in x direction
    [[nodiscard]] Core::LinAlg::SerialDenseVector body_forces() const
    {
      Core::IO::InputParameterContainer parameters;
      parameters.add("ONOFF", std::vector<int>{1, 0, 0});
      parameters.add("VAL", std::vector<double>{1.0, 0.0, 0.0});
      parameters.add("FUNCT", std::vector<std::optional<int>>(3));
      const Core::Conditions::Condition condition(0, Core::Conditions::VolumeNeumann, false,
          Core::Conditions::geometry_type_volume, Core::Conditions::EntityType::legacy_id, {},
          parameters);
      Teuchos::ParameterList params;
      params.set("total time", 0.0);
      std::vector<int> lm;
      Core::LinAlg::SerialDenseVector forces(24);
      element().evaluate_neumann(params, *discretization_, condition, lm, forces, nullptr);
      return forces;
    }

    static void expect_near(const Core::LinAlg::Tensor<double, 3, 3>& actual,
        const Core::LinAlg::Tensor<double, 3, 3>& expected)
    {
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) EXPECT_NEAR(actual(i, j), expected(i, j), 1.0e-12);
    }

    const Core::LinAlg::Tensor<double, 3, 3> G_ = {
        {{1.1, 0.2, 0.0}, {-0.1, 0.9, 0.05}, {0.0, 0.1, 1.2}}};

    MPI_Comm comm_;
    std::shared_ptr<Core::FE::Discretization> discretization_;
    std::shared_ptr<Core::LinAlg::Vector<double>> displacements_;

    Core::Utils::SingletonOwnerRegistry::ScopeGuard guard_;
  };

  TEST_F(SolidStateTransferTest, GathersDeformationGradientOfMaterial)
  {
    const auto state = element().gather_state_for_transfer(*discretization_);
    ASSERT_TRUE(state.has_value());
    ASSERT_EQ(state->size(), 8);
    for (const auto& values : *state)
    {
      ASSERT_EQ(values.size(), 1);
      expect_near(std::get<PositiveDeterminantTensor>(values[0]).value, G_);
    }
  }

  TEST_F(SolidStateTransferTest, MaterialSeesReceivedDeformationGradient)
  {
    const Core::LinAlg::Tensor<double, 3, 3> H = {
        {{0.95, -0.1, 0.1}, {0.0, 1.05, 0.0}, {0.2, 0.0, 1.0}}};

    const std::vector<Discret::Elements::TransferredGaussPointValues> received(
        8, Discret::Elements::TransferredGaussPointValues{PositiveDeterminantTensor{H}});
    element().receive_transferred_state(*discretization_, received);

    const auto state = element().gather_state_for_transfer(*discretization_);
    ASSERT_TRUE(state.has_value());
    for (const auto& values : *state)
      expect_near(std::get<PositiveDeterminantTensor>(values[0]).value, H);
  }

  TEST_F(SolidStateTransferTest, BodyForceActsOnReferenceVolumeOfMaterial)
  {
    // the unit cube has the reference volume 1
    for (int node = 0; node < 8; ++node) EXPECT_NEAR(body_forces()(3 * node), 0.125, 1.0e-12);

    // the received deformation gradient H corrects the reference configuration by F_0 = G^-1 H,
    // whose material occupies the reference volume det G / det H
    const Core::LinAlg::Tensor<double, 3, 3> H = {
        {{0.95, -0.1, 0.1}, {0.0, 1.05, 0.0}, {0.2, 0.0, 1.0}}};
    const std::vector<Discret::Elements::TransferredGaussPointValues> received(
        8, Discret::Elements::TransferredGaussPointValues{PositiveDeterminantTensor{H}});
    element().receive_transferred_state(*discretization_, received);

    const double material_volume = Core::LinAlg::det(G_) / Core::LinAlg::det(H);
    for (int node = 0; node < 8; ++node)
    {
      EXPECT_NEAR(body_forces()(3 * node), 0.125 * material_volume, 1.0e-12);
      EXPECT_NEAR(body_forces()(3 * node + 1), 0.0, 1.0e-12);
    }
  }
}  // namespace
