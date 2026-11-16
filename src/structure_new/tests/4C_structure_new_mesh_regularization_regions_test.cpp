// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_fem_condition.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_global_data.hpp"
#include "4C_io_gridgenerator.hpp"
#include "4C_io_input_parameter_container.templates.hpp"
#include "4C_io_pstream.hpp"
#include "4C_linalg_fixedsizematrix.hpp"
#include "4C_mat_material_factory.hpp"
#include "4C_mat_par_bundle.hpp"
#include "4C_material_parameter_base.hpp"
#include "4C_solid_ele_calc_lib_integration.hpp"
#include "4C_structure_new_input.hpp"
#include "4C_structure_new_mesh_regularization.hpp"
#include "4C_utils_singleton_owner.hpp"

#include <functional>

namespace
{
  using namespace FourC;

  void add_material(const int id)
  {
    Core::IO::InputParameterContainer stvenant;
    stvenant.add("YOUNG", 1.0);
    stvenant.add("NUE", 0.3);
    stvenant.add("DENS", 1.0);
    Global::Problem::instance()->materials()->insert(
        id, Mat::make_parameter(id, Core::Materials::MaterialType::m_stvenant, stvenant));
  }

  //! a row of hex8 elements of material 1 along x on [0, num_elements] x [0, 1] x [0, 1]
  std::shared_ptr<Core::FE::Discretization> make_row_of_elements(
      const MPI_Comm comm, const int num_elements)
  {
    auto structure = std::make_shared<Core::FE::Discretization>("structure", comm, 3);
    Core::IO::GridGenerator::RectangularCuboidInputs inputs{};
    inputs.bottom_corner_point_ = {0.0, 0.0, 0.0};
    inputs.top_corner_point_ = {static_cast<double>(num_elements), 1.0, 1.0};
    inputs.interval_ = {num_elements, 1, 1};
    inputs.node_gid_of_first_new_node_ = 0;
    inputs.elementtype_ = "SOLID";
    inputs.cell_type = Core::FE::CellType::hex8;
    inputs.element_arguments.add("MAT", 1);
    inputs.element_arguments.add("KINEM", Solid::KinemType::nonlinearTotLag);
    inputs.element_arguments.add("INTEGRATION",
        Discret::Elements::make_default_solid_integration_rules<Core::FE::CellType::hex8>());
    Core::IO::GridGenerator::create_rectangular_cuboid_discretization(*structure, inputs, true);
    structure->fill_complete(Core::FE::OptionsFillComplete::none());
    return structure;
  }

  //! add a condition with the row nodes that satisfy @p predicate
  void add_condition(Core::FE::Discretization& structure, const std::string& name, const int id,
      const Core::Conditions::GeometryType geometry_type,
      const std::function<bool(const Core::LinAlg::Matrix<3, 1>&)>& predicate)
  {
    std::vector<int> nodes;
    for (const auto& node : structure.my_row_node_range())
    {
      const Core::LinAlg::Matrix<3, 1> x(node.x().data());
      if (predicate(x)) nodes.push_back(node.global_id());
    }
    structure.set_condition(
        name, std::make_shared<Core::Conditions::Condition>(id, Core::Conditions::ElementTag, true,
                  geometry_type, Core::Conditions::EntityType::legacy_id, nodes,
                  Core::IO::InputParameterContainer()));
  }

  class MeshRegularizationRegionsTest : public testing::Test
  {
   protected:
    MeshRegularizationRegionsTest()
    {
      Core::IO::cout.setup(false, false, false, Core::IO::standard, comm_, 0, 0, "dummyFilePrefix");
      add_material(1);
    }

    ~MeshRegularizationRegionsTest() override { Core::IO::cout.close(); }

    const Core::Utils::SingletonOwnerRegistry::ScopeGuard guard_;
    const MPI_Comm comm_ = MPI_COMM_WORLD;
  };

  TEST_F(MeshRegularizationRegionsTest, FixesNodesAtRegionBoundariesAndMaterialInterfaces)
  {
    add_material(2);

    // a row of four elements along x: material 1 for x < 2, material 2 for x > 2
    const auto structure = make_row_of_elements(comm_, 4);

    for (int lid = 0; lid < structure->num_my_col_elements(); ++lid)
    {
      Core::Elements::Element& element = *structure->l_col_element(lid);
      double center = 0.0;
      for (int i = 0; i < element.num_node(); ++i) center += element.nodes()[i]->x()[0];
      if (center / element.num_node() > 2.0) element.set_material(0, Mat::factory(2));
    }

    // the region consists of the elements with x < 3
    add_condition(*structure, Solid::MeshRegularization::region_condition_name, 0,
        Core::Conditions::geometry_type_volume, [](const auto& x) { return x(0) < 3.0 + 1.0e-12; });
    structure->fill_complete({.assign_degrees_of_freedom = false,
        .init_elements = false,
        .do_boundary_conditions = true});

    const std::set<int> fixed = Solid::MeshRegularization::fixed_region_nodes(*structure);

    for (const auto& node : structure->my_row_node_range())
    {
      const double x = node.x()[0];
      const bool is_fixed = fixed.contains(node.global_id());
      if (x < 1.5)
      {
        EXPECT_FALSE(is_fixed) << "node at x = " << x << " is inside the region";
      }
      else if (x < 3.5)
      {
        EXPECT_TRUE(is_fixed) << "node at x = " << x
                              << " is at a material interface or at the boundary of the region";
      }
      else
      {
        EXPECT_FALSE(is_fixed) << "node at x = " << x << " is outside of the region";
      }
    }
    EXPECT_EQ(fixed.size(), 8);
  }

  TEST_F(MeshRegularizationRegionsTest, FixesNodesOfConditionsExceptDirichletAndContact)
  {
    // the region consists of all elements, on the faces x = 0 a Robin condition, x = 3 a
    // Neumann condition, y = 0 a Dirichlet and y = 1 a contact condition
    const auto structure = make_row_of_elements(comm_, 3);
    const auto all = [](const Core::LinAlg::Matrix<3, 1>&) { return true; };
    add_condition(*structure, Solid::MeshRegularization::region_condition_name, 0,
        Core::Conditions::geometry_type_volume, all);
    add_condition(*structure, "RobinSpringDashpot", 1, Core::Conditions::geometry_type_surface,
        [](const auto& x) { return x(0) < 1.0e-12; });
    add_condition(*structure, "SurfaceNeumann", 2, Core::Conditions::geometry_type_surface,
        [](const auto& x) { return x(0) > 3.0 - 1.0e-12; });
    add_condition(*structure, "Dirichlet", 3, Core::Conditions::geometry_type_surface,
        [](const auto& x) { return x(1) < 1.0e-12; });
    add_condition(*structure, "Contact", 4, Core::Conditions::geometry_type_surface,
        [](const auto& x) { return x(1) > 1.0 - 1.0e-12; });
    structure->fill_complete({.assign_degrees_of_freedom = false,
        .init_elements = false,
        .do_boundary_conditions = true});

    const std::set<int> fixed = Solid::MeshRegularization::fixed_region_nodes(*structure);

    for (const auto& node : structure->my_row_node_range())
    {
      const double x = node.x()[0];
      const bool on_robin_or_neumann = x < 1.0e-12 || x > 3.0 - 1.0e-12;
      EXPECT_EQ(fixed.contains(node.global_id()), on_robin_or_neumann) << "node at x = " << x;
    }
  }
}  // namespace
