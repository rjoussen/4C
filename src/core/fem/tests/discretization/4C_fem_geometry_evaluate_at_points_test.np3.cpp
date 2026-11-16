// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_config.hpp"

#include "4C_fem_geometry_evaluate_at_points.hpp"

#include "4C_comm_mpi_utils.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_fem_discretization_utils.hpp"
#include "4C_fem_general_element.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_fem_general_utils_fem_shapefunctions.hpp"
#include "4C_io_pstream.hpp"
#include "4C_linalg_vector.hpp"
#include "4C_unittest_utils_assertions_test.hpp"
#include "4C_unittest_utils_create_discretization_helper_test.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <vector>

namespace
{
  using namespace FourC;

  using Point = Core::Geo::PointToEvaluate<int>;

  class EvaluateAtPointsTest : public testing::Test
  {
   public:
    EvaluateAtPointsTest()
    {
      comm_ = MPI_COMM_WORLD;
      discretization_ = std::make_shared<Core::FE::Discretization>("dummy", comm_, 3);
      TESTING::fill_discretization_hyper_cube(*discretization_, 4, comm_);
      Core::IO::cout.setup(false, false, false, Core::IO::standard, comm_, 0, 0, "dummyFilePrefix");
      discretization_->fill_complete(Core::FE::OptionsFillComplete::none());
    }

    void TearDown() override { Core::IO::cout.close(); }

    static Core::LinAlg::Matrix<3, 1> position(const Core::Nodes::Node& node)
    {
      Core::LinAlg::Matrix<3, 1> x;
      for (int d = 0; d < 3; ++d) x(d) = node.x()[d];
      return x;
    }

    //! a trilinear field, which the hex8 elements represent exactly
    static double field(const Core::LinAlg::Matrix<3, 1>& x)
    {
      return 1.0 + 2.0 * x(0) - x(1) + 3.0 * x(2) + x(0) * x(1) * x(2);
    }

    //! the field interpolated in an element, and whether the owner of the element evaluates it
    [[nodiscard]] std::vector<double> interpolate_field(
        const Core::Elements::Element& element, const Core::LinAlg::Matrix<3, 1>& xi) const
    {
      Core::LinAlg::Matrix<8, 1> shape_functions;
      Core::FE::shape_function<Core::FE::CellType::hex8>(xi, shape_functions);
      double value = 0.0;
      for (int i = 0; i < 8; ++i)
        value += shape_functions(i) * field(position(*element.nodes()[i]));
      const bool evaluated_by_owner = element.owner() == Core::Communication::my_mpi_rank(comm_);
      return {value, evaluated_by_owner ? 1.0 : 0.0};
    }

    std::vector<std::optional<std::vector<double>>> evaluate(const std::vector<Point>& points,
        const double max_violation = 0.0,
        const std::function<bool(const Core::Elements::Element&, const int&)>& accept = {}) const
    {
      return Core::Geo::evaluate_at_points(
          *discretization_, points, position,
          [&](const Core::Elements::Element& element, const Core::LinAlg::Matrix<3, 1>& xi,
              const Core::LinAlg::Matrix<3, 1>&) { return interpolate_field(element, xi); },
          max_violation, accept);
    }

    static Core::LinAlg::Matrix<3, 1> make_point(double x, double y, double z)
    {
      Core::LinAlg::Matrix<3, 1> point;
      point(0) = x;
      point(1) = y;
      point(2) = z;
      return point;
    }

    //! sheared configuration: x = X + 0.3 * Z * e_x
    static Core::LinAlg::Matrix<3, 1> sheared_position(const Core::Nodes::Node& node)
    {
      Core::LinAlg::Matrix<3, 1> x = position(node);
      x(0) += 0.3 * node.x()[2];
      return x;
    }

    //! map parameter space coordinates of an element to the sheared configuration
    static Core::LinAlg::Matrix<3, 1> sheared_point(
        const Core::Elements::Element& element, const Core::LinAlg::Matrix<3, 1>& xi)
    {
      Core::LinAlg::Matrix<8, 1> shape_functions;
      Core::FE::shape_function<Core::FE::CellType::hex8>(xi, shape_functions);
      Core::LinAlg::Matrix<3, 1> x(Core::LinAlg::Initialization::zero);
      for (int i = 0; i < 8; ++i)
        x.update(shape_functions(i), sheared_position(*element.nodes()[i]), 1.0);
      return x;
    }

    //! locate a point of the sheared configuration among all column elements
    [[nodiscard]] std::optional<Core::Geo::PointInElement> locate_sheared(
        const Core::LinAlg::Matrix<3, 1>& point) const
    {
      std::vector<const Core::Elements::Element*> elements;
      for (auto element : discretization_->my_col_element_range())
        elements.push_back(element.user_element());
      return Core::Geo::locate_point_in_elements(elements, point, sheared_position);
    }

    MPI_Comm comm_;
    std::shared_ptr<Core::FE::Discretization> discretization_;
  };

  TEST_F(EvaluateAtPointsTest, LocatesPointsInEveryElement)
  {
    // a point in every element of the sheared mesh is found and mapped back exactly
    const Core::LinAlg::Matrix<3, 1> xi = make_point(0.2, -0.7, 0.4);
    for (auto element : discretization_->my_col_element_range())
    {
      const auto location = locate_sheared(sheared_point(*element.user_element(), xi));
      ASSERT_TRUE(location.has_value());
      EXPECT_EQ(location->element->id(), element.global_id());
      FOUR_C_EXPECT_NEAR(location->xi, xi, 1.0e-10);
    }
  }

  TEST_F(EvaluateAtPointsTest, LocatesPointsOutsideInTheNearestElement)
  {
    // points outside of the corner element 0, slightly and far outside (not sheared in y)
    if (!discretization_->have_global_element(0)) return;
    const Core::Elements::Element& element = *discretization_->g_element(0);
    for (const auto& xi : {make_point(-1.0 - 1.0e-9, 0.0, 0.0), make_point(0.0, -1.2, 0.0)})
    {
      const auto location = locate_sheared(sheared_point(element, xi));
      ASSERT_TRUE(location.has_value());
      EXPECT_EQ(location->element->id(), 0);
      FOUR_C_EXPECT_NEAR(location->xi, xi, 1.0e-10);
    }
  }

#ifdef FOUR_C_WITH_ARBORX
  // the search for the elements containing the points requires ArborX
  TEST_F(EvaluateAtPointsTest, EvaluatesOnOwnersOfElements)
  {
    // points spread over the whole cube, which differ between the processors
    const int my_rank = Core::Communication::my_mpi_rank(comm_);
    std::vector<Point> points;
    for (int i = 0; i < 20; ++i)
    {
      const double s = (i + 0.37 * (my_rank + 1)) / 21.0;
      points.push_back(
          {.position = make_point(s, std::fmod(3.1 * s, 1.0), std::fmod(7.3 * s, 1.0))});
    }

    const auto values = evaluate(points);

    ASSERT_EQ(values.size(), points.size());
    for (std::size_t p = 0; p < points.size(); ++p)
    {
      ASSERT_TRUE(values[p].has_value());
      EXPECT_NEAR((*values[p])[0], field(points[p].position), 1.0e-12);
      EXPECT_EQ((*values[p])[1], 1.0);
    }
  }

  TEST_F(EvaluateAtPointsTest, LocatesPointsOutsideUpToTheMaximumViolation)
  {
    // outside of the cube with a violation of about 0.008 and 0.9 in parameter space, and far away
    const std::vector<Point> points = {{.position = make_point(1.001, 0.4, 0.6)},
        {.position = make_point(-0.1125, 0.1, 0.1)}, {.position = make_point(2.0, 2.0, 2.0)}};

    const auto values = evaluate(points, 1.0);
    for (int p : {0, 1})
    {
      ASSERT_TRUE(values[p].has_value());
      EXPECT_NEAR((*values[p])[0], field(points[p].position), 1.0e-12);
    }
    EXPECT_FALSE(values[2].has_value());

    const auto values_inside = evaluate(points);
    for (const auto& value : values_inside) EXPECT_FALSE(value.has_value());
  }

  TEST_F(EvaluateAtPointsTest, LocatesPointsOnlyInAcceptedElements)
  {
    // only the elements with x > 0.5 are accepted, and the data of the point decides
    const std::vector<Point> points = {{.position = make_point(0.2, 0.3, 0.4), .data = 0},
        {.position = make_point(0.8, 0.3, 0.4), .data = 0},
        {.position = make_point(0.2, 0.3, 0.4), .data = 1}};

    const auto accept = [](const Core::Elements::Element& element, const int& data)
    { return data == 1 || position(*element.nodes()[0])(0) >= 0.5; };
    const auto values = evaluate(points, 0.0, accept);

    EXPECT_FALSE(values[0].has_value());
    ASSERT_TRUE(values[1].has_value());
    EXPECT_NEAR((*values[1])[0], field(points[1].position), 1.0e-12);
    ASSERT_TRUE(values[2].has_value());
    EXPECT_NEAR((*values[2])[0], field(points[2].position), 1.0e-12);
  }
#endif

  TEST_F(EvaluateAtPointsTest, ComputesBoundingBoxDiagonal)
  {
    // the cube is divided into 4 x 4 x 4 elements
    EXPECT_NEAR(Core::Geo::bounding_box_diagonal(*discretization_->l_row_element(0), position),
        0.25 * std::sqrt(3.0), 1.0e-14);
  }

#ifdef FOUR_C_WITH_ARBORX
  TEST_F(EvaluateAtPointsTest, InterpolatesNodalValues)
  {
    discretization_->fill_complete({.assign_degrees_of_freedom = true,
        .init_elements = false,
        .do_boundary_conditions = false});

    // two vectors with the trilinear field scaled by the dof index and its negative
    std::vector<Core::LinAlg::Vector<double>> vectors;
    vectors.emplace_back(*discretization_->dof_col_map());
    vectors.emplace_back(*discretization_->dof_col_map());
    for (int lid = 0; lid < discretization_->num_my_col_nodes(); ++lid)
    {
      const Core::Nodes::Node& node = *discretization_->l_col_node(lid);
      const std::vector<int> dofs = discretization_->dof(0, &node);
      for (int d = 0; d < 3; ++d)
      {
        const int dof_lid = discretization_->dof_col_map()->lid(dofs[d]);
        vectors[0].get_values()[dof_lid] = (d + 1) * field(position(node));
        vectors[1].get_values()[dof_lid] = -(d + 1) * field(position(node));
      }
    }

    std::vector<Point> points;
    for (int i = 0; i < 10; ++i)
    {
      const double s = (i + 0.5) / 10.0;
      points.push_back(
          {.position = make_point(s, std::fmod(2.3 * s, 1.0), std::fmod(5.7 * s, 1.0))});
    }

    const auto interpolate = [&](const Core::Elements::Element& element,
                                 const Core::LinAlg::Matrix<3, 1>& xi,
                                 const Core::LinAlg::Matrix<3, 1>&)
    { return Core::Geo::interpolate_nodal_values(*discretization_, element, xi, vectors); };
    const auto values =
        Core::Geo::evaluate_at_points(*discretization_, points, position, interpolate);

    for (std::size_t p = 0; p < points.size(); ++p)
    {
      ASSERT_TRUE(values[p].has_value());
      ASSERT_EQ(values[p]->size(), 2);
      for (const std::vector<double>& vector_values : *values[p])
        ASSERT_EQ(vector_values.size(), 3);
      for (int d = 0; d < 3; ++d)
      {
        EXPECT_NEAR((*values[p])[0][d], (d + 1) * field(points[p].position), 1.0e-12);
        EXPECT_NEAR((*values[p])[1][d], -(d + 1) * field(points[p].position), 1.0e-12);
      }
    }
  }
#endif

  TEST_F(EvaluateAtPointsTest, GathersTheElementsOfNodesAndPatches)
  {
    // element (i, j, k) of the 4x4x4 hyper cube has the id 16 i + 4 j + k, node (i, j, k) 25 i +
    // 5 j + k
    constexpr int n = 4;
    const auto elements_between =
        [](const std::array<int, 3>& first, const std::array<int, 3>& last)
    {
      std::set<int> ids;
      for (int i = std::max(first[0], 0); i <= std::min(last[0], n - 1); ++i)
        for (int j = std::max(first[1], 0); j <= std::min(last[1], n - 1); ++j)
          for (int k = std::max(first[2], 0); k <= std::min(last[2], n - 1); ++k)
            ids.insert(i * n * n + j * n + k);
      return ids;
    };

    const std::map<int, std::vector<int>> node_elements =
        Core::FE::column_node_elements(*discretization_);
    for (auto node : discretization_->my_col_node_range())
    {
      const int id = node.global_id();
      const int i = id / ((n + 1) * (n + 1)), j = id / (n + 1) % (n + 1), k = id % (n + 1);
      const std::vector<int>& elements = node_elements.at(id);
      EXPECT_EQ(std::set<int>(elements.begin(), elements.end()),
          elements_between({i - 1, j - 1, k - 1}, {i, j, k}));
    }

    const Core::LinAlg::Map patch_elements =
        Core::FE::patch_element_map(*discretization_, node_elements);
    for (auto element : discretization_->my_row_element_range())
    {
      const int id = element.global_id();
      const int i = id / (n * n), j = id / n % n, k = id % n;
      for (const int neighbor : elements_between({i - 1, j - 1, k - 1}, {i + 1, j + 1, k + 1}))
        EXPECT_TRUE(patch_elements.my_gid(neighbor)) << id << " " << neighbor;
    }
  }
}  // namespace
