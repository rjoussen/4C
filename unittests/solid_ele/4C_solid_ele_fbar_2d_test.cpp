// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_fem_discretization.hpp"
#include "4C_global_data.hpp"
#include "4C_io_input_parameter_container.templates.hpp"
#include "4C_io_pstream.hpp"
#include "4C_linalg_serialdensematrix.hpp"
#include "4C_linalg_serialdensevector.hpp"
#include "4C_linalg_vector.hpp"
#include "4C_mat_material_factory.hpp"
#include "4C_mat_par_bundle.hpp"
#include "4C_material_parameter_base.hpp"
#include "4C_solid_ele.hpp"
#include "4C_solid_ele_calc_lib_integration.hpp"
#include "4C_structure_new_input.hpp"
#include "4C_utils_singleton_owner.hpp"

#include <array>

namespace
{
  using namespace FourC;
  using Mat::HistoryTransfer::PositiveDeterminantTensor;

  //! a single distorted quad4 element with F-bar
  class SolidFBar2DTest : public ::testing::Test
  {
   protected:
    void SetUp() override
    {
      Core::IO::InputParameterContainer stvenant;
      stvenant.add("YOUNG", 1.0);
      stvenant.add("NUE", 0.45);
      stvenant.add("DENS", 1.0);
      Global::Problem::instance()->materials()->insert(
          1, Mat::make_parameter(1, Core::Materials::MaterialType::m_stvenant, stvenant));

      comm_ = MPI_COMM_WORLD;
      Core::IO::cout.setup(false, false, false, Core::IO::standard, comm_, 0, 0, "dummyFilePrefix");
    }

    void TearDown() override { Core::IO::cout.close(); }

    //! the discretization of the element with the given plane assumption
    void create_element(const Discret::Elements::PlaneAssumption plane_assumption)
    {
      discretization_ = std::make_shared<Core::FE::Discretization>("dummy", comm_, 2);
      const std::array<std::vector<double>, 4> positions = {
          std::vector{0.0, 0.0}, {1.2, 0.1}, {1.0, 0.9}, {-0.1, 1.1}};
      for (int i = 0; i < 4; ++i) discretization_->add_node(positions[i], i, nullptr);

      Core::IO::InputParameterContainer arguments;
      arguments.add("MAT", 1);
      arguments.add("KINEM", Solid::KinemType::nonlinearTotLag);
      arguments.add("TECH", Discret::Elements::ElementTechnology::fbar);
      arguments.add("THICKNESS", 1.0);
      arguments.add("PLANE_ASSUMPTION", plane_assumption);
      arguments.add("INTEGRATION",
          Discret::Elements::make_default_solid_integration_rules<Core::FE::CellType::quad4>());
      auto element = std::make_shared<Discret::Elements::Solid<2>>(0, 0);
      const std::array<int, 4> node_ids = {0, 1, 2, 3};
      element->set_node_ids(4, node_ids.data());
      element->read_element("SOLID", Core::FE::CellType::quad4, arguments, {});
      discretization_->add_element(element);
      discretization_->fill_complete();
    }

    //! internal force and stiffness of the element at the nodal displacements u
    void evaluate(const std::array<double, 8>& u, Core::LinAlg::SerialDenseVector& force,
        Core::LinAlg::SerialDenseMatrix& stiffness) const
    {
      Core::LinAlg::Vector<double> displacements(*discretization_->dof_row_map(), true);
      for (int i = 0; i < 8; ++i) displacements.replace_local_value(i, u[i]);
      discretization_->set_state("displacement", displacements);

      Teuchos::ParameterList params;
      params.set<std::string>("action", "calc_struct_nlnstiff");
      params.set("total time", 1.0);
      params.set("delta time", 1.0);
      Core::Elements::LocationArray location(1);
      element().location_vector(*discretization_, location);
      force.size(8);
      stiffness.shape(8, 8);
      Core::LinAlg::SerialDenseMatrix mass;
      Core::LinAlg::SerialDenseVector unused1, unused2;
      element().evaluate(
          params, *discretization_, location[0].lm_, stiffness, mass, force, unused1, unused2);
    }

    //! compare the stiffness with central differences of the internal force at u_
    void expect_stiffness_is_derivative_of_internal_force() const
    {
      Core::LinAlg::SerialDenseVector force;
      Core::LinAlg::SerialDenseMatrix stiffness;
      evaluate(u_, force, stiffness);

      constexpr double h = 1.0e-6;
      for (int j = 0; j < 8; ++j)
      {
        std::array<double, 8> u_plus = u_;
        std::array<double, 8> u_minus = u_;
        u_plus[j] += h;
        u_minus[j] -= h;
        Core::LinAlg::SerialDenseVector force_plus, force_minus;
        Core::LinAlg::SerialDenseMatrix unused;
        evaluate(u_plus, force_plus, unused);
        evaluate(u_minus, force_minus, unused);
        for (int i = 0; i < 8; ++i)
          EXPECT_NEAR(stiffness(i, j), (force_plus(i) - force_minus(i)) / (2.0 * h), 1.0e-7)
              << "entry " << i << ", " << j;
      }
    }

    [[nodiscard]] Discret::Elements::Solid<2>& element() const
    {
      return dynamic_cast<Discret::Elements::Solid<2>&>(*discretization_->l_row_element(0));
    }

    //! inhomogeneous nodal displacements
    static constexpr std::array<double, 8> u_ = {0.0, 0.0, 0.15, -0.05, 0.1, -0.2, -0.05, -0.1};

    MPI_Comm comm_;
    std::shared_ptr<Core::FE::Discretization> discretization_;

    Core::Utils::SingletonOwnerRegistry::ScopeGuard guard_;
  };

  TEST_F(SolidFBar2DTest, StiffnessIsDerivativeOfInternalForce)
  {
    create_element(Discret::Elements::PlaneAssumption::plane_strain);
    expect_stiffness_is_derivative_of_internal_force();
  }

  TEST_F(SolidFBar2DTest, StiffnessIsDerivativeOfInternalForceAfterTransfer)
  {
    create_element(Discret::Elements::PlaneAssumption::plane_strain);

    // a received state that differs between the Gauss points, as after a mesh movement
    Core::LinAlg::SerialDenseVector force;
    Core::LinAlg::SerialDenseMatrix stiffness;
    evaluate(u_, force, stiffness);
    std::vector<Discret::Elements::TransferredGaussPointValues> received;
    for (int gp = 0; gp < 4; ++gp)
    {
      const Core::LinAlg::Tensor<double, 3, 3> H = {
          {{1.05 + 0.03 * gp, 0.1, 0.0}, {-0.05 * gp, 0.9, 0.0}, {0.0, 0.0, 1.0}}};
      received.push_back(
          Discret::Elements::TransferredGaussPointValues{PositiveDeterminantTensor{H}});
    }
    element().receive_transferred_state(*discretization_, received);

    expect_stiffness_is_derivative_of_internal_force();
  }

  TEST_F(SolidFBar2DTest, MaterialSeesDeterminantOfCentroid)
  {
    create_element(Discret::Elements::PlaneAssumption::plane_strain);

    Core::LinAlg::SerialDenseVector force;
    Core::LinAlg::SerialDenseMatrix stiffness;
    evaluate(u_, force, stiffness);

    // the determinant of the deformation gradient at the centroid (the shape functions of the
    // bilinear element have the derivatives +-1/4 (1 +- eta) at xi = 0)
    const auto& x = discretization_;
    Core::LinAlg::Tensor<double, 2, 2> jacobian{};
    Core::LinAlg::Tensor<double, 2, 2> current_jacobian{};
    const std::array<std::array<double, 2>, 4> derivatives = {
        std::array{-0.25, -0.25}, {0.25, -0.25}, {0.25, 0.25}, {-0.25, 0.25}};
    for (int n = 0; n < 4; ++n)
    {
      for (int i = 0; i < 2; ++i)
      {
        for (int j = 0; j < 2; ++j)
        {
          jacobian(i, j) += x->g_node(n)->x()[i] * derivatives[n][j];
          current_jacobian(i, j) += (x->g_node(n)->x()[i] + u_[2 * n + i]) * derivatives[n][j];
        }
      }
    }
    const double centroid_determinant =
        Core::LinAlg::det(current_jacobian) / Core::LinAlg::det(jacobian);

    // F_bar = (det F_0 / det F)^(1/2) F in the plane, without out-of-plane stretch
    const auto state = element().gather_state_for_transfer(*discretization_);
    ASSERT_TRUE(state.has_value());
    ASSERT_EQ(state->size(), 4);
    for (const auto& values : *state)
    {
      const auto& F = std::get<PositiveDeterminantTensor>(values[0]).value;
      EXPECT_NEAR(Core::LinAlg::det(F), centroid_determinant, 1.0e-12);
      EXPECT_NEAR(F(2, 2), 1.0, 1.0e-14);
    }
  }

  TEST_F(SolidFBar2DTest, RejectsPlaneStress)
  {
    EXPECT_ANY_THROW(create_element(Discret::Elements::PlaneAssumption::plane_stress));
  }
}  // namespace
