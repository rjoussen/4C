// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_utils_local_newton.hpp"

FOUR_C_NAMESPACE_OPEN

namespace
{
  TEST(CoreUtilsLocalNewtonTest, NewtonScalar)
  {
    auto residuum_and_jacobian = [](double x) -> std::tuple<double, double>
    {
      double residuum = 3 * std::pow(x, 3) + 2 * std ::pow(x, 2) + 4 * x + 1;
      double jacobian = 9 * std::pow(x, 2) + 4 * x + 4;
      return {residuum, jacobian};
    };

    auto [x_with_jac, jacobian] =
        Core::Utils::solve_local_newton_and_return_jacobian(residuum_and_jacobian, 0.0, 1e-9);

    EXPECT_NEAR(x_with_jac, -0.271887376775884, 1e-8);
    EXPECT_NEAR(jacobian, 3.577755203747107557, 1e-8);

    auto x = Core::Utils::solve_local_newton(residuum_and_jacobian, 0.0, 1e-9);

    EXPECT_NEAR(x, -0.271887376775884, 1e-8);
  }

  TEST(CoreUtilsLocalNewtonTest, SolveLocalNewtonWithStatusReturnsNonConvergence)
  {
    auto residuum_and_jacobian = [](double x) -> std::tuple<double, double>
    {
      double residuum = x + 1.0;
      double jacobian = -1.0;  // deliberately wrong jacobian to trigger non-convergence
      return {residuum, jacobian};
    };

    auto result = Core::Utils::solve_local_newton_with_status(residuum_and_jacobian, 0.0, 1e-9, 1);

    EXPECT_FALSE(result.is_converged);
    EXPECT_EQ(result.iteration_count, 1);
    EXPECT_NEAR(result.x, 1.0, 1e-12);
    EXPECT_NEAR(result.jacobian, -1.0, 1e-12);
    EXPECT_NEAR(result.residuum_norm, 2.0, 1e-12);

    EXPECT_THROW((void)Core::Utils::solve_local_newton(residuum_and_jacobian, 0.0, 1e-9, 1),
        Core::Exception);
  }


  TEST(CoreUtilsLocalNewtonTest, SolveLocalNewtonWithStatusStopsAtSingularJacobian)
  {
    // f(x) = x^2 - 1 has a singular jacobian at the initial guess x = 0
    auto residuum_and_jacobian = [](double x) -> std::tuple<double, double>
    { return {x * x - 1.0, 2.0 * x}; };

    auto result = Core::Utils::solve_local_newton_with_status(residuum_and_jacobian, 0.0, 1e-9);

    EXPECT_FALSE(result.is_converged);
    EXPECT_EQ(result.iteration_count, 0);
    EXPECT_EQ(result.x, 0.0);
  }

  TEST(CoreUtilsLocalNewtonTest, NewtonVector)
  {
    auto residuum_and_jacobian = [](const Core::LinAlg::Matrix<2, 1>& x)
        -> std::tuple<Core::LinAlg::Matrix<2, 1>, Core::LinAlg::Matrix<2, 2>>
    {
      Core::LinAlg::Matrix<2, 1> residuum(Core::LinAlg::Initialization::uninitialized);
      Core::LinAlg::Matrix<2, 2> jacobian(Core::LinAlg::Initialization::uninitialized);

      residuum(0) = std::exp(x(0) * x(1)) - 1;
      residuum(1) = 2 * std::exp(x(0) * x(1)) - x(0);

      jacobian(0, 0) = x(1) * std::exp(x(0) * x(1));
      jacobian(0, 1) = x(0) * std::exp(x(0) * x(1));

      jacobian(1, 0) = 2 * x(1) * std::exp(x(0) * x(1)) - 1;
      jacobian(1, 1) = 2 * x(0) * std::exp(x(0) * x(1));

      return {residuum, jacobian};
    };

    Core::LinAlg::Matrix<2, 1> x_0(Core::LinAlg::Initialization::zero);
    x_0(0) = 1.1;
    x_0(1) = 0.1;

    auto [x_with_jac, jacobian] =
        Core::Utils::solve_local_newton_and_return_jacobian(residuum_and_jacobian, x_0, 1e-9);

    EXPECT_NEAR(x_with_jac(0), 2, 1e-8);
    EXPECT_NEAR(x_with_jac(1), 0, 1e-8);


    auto x = Core::Utils::solve_local_newton(residuum_and_jacobian, x_0, 1e-9);

    EXPECT_NEAR(x(0), 2, 1e-8);
    EXPECT_NEAR(x(1), 0, 1e-8);
  }

  TEST(CoreUtilsLocalNewtonTest, NewtonSerialDenseVector)
  {
    auto residuum_and_jacobian = [](const Core::LinAlg::SerialDenseVector& x)
        -> std::tuple<Core::LinAlg::SerialDenseVector, Core::LinAlg::SerialDenseMatrix>
    {
      Core::LinAlg::SerialDenseVector residuum(2, true);
      Core::LinAlg::SerialDenseMatrix jacobian(2, 2, true);

      residuum(0) = std::exp(x(0) * x(1)) - 1;
      residuum(1) = 2 * std::exp(x(0) * x(1)) - x(0);

      jacobian(0, 0) = x(1) * std::exp(x(0) * x(1));
      jacobian(0, 1) = x(0) * std::exp(x(0) * x(1));
      jacobian(1, 0) = 2 * x(1) * std::exp(x(0) * x(1)) - 1;
      jacobian(1, 1) = 2 * x(0) * std::exp(x(0) * x(1));

      return {residuum, jacobian};
    };

    Core::LinAlg::SerialDenseVector x_0(2, true);
    x_0(0) = 1.1;
    x_0(1) = 0.1;

    auto [x_with_jac, jacobian] =
        Core::Utils::solve_local_newton_and_return_jacobian(residuum_and_jacobian, x_0, 1e-9);

    EXPECT_NEAR(x_with_jac(0), 2, 1e-8);
    EXPECT_NEAR(x_with_jac(1), 0, 1e-8);

    auto x = Core::Utils::solve_local_newton(residuum_and_jacobian, x_0, 1e-9);

    EXPECT_NEAR(x(0), 2, 1e-8);
    EXPECT_NEAR(x(1), 0, 1e-8);
  }

  // Definition of our custom types:
  struct CustomScalarType
  {
    double value_ = 0.0;
    explicit CustomScalarType(double value) : value_(value) {}

    explicit operator double() const { return value_; }
  };

  bool operator>(CustomScalarType x, CustomScalarType y) { return x.value_ > y.value_; }
  bool operator<=(CustomScalarType x, CustomScalarType y) { return x.value_ <= y.value_; }

  struct CustomVectorType
  {
    double value_ = 0.0;
    explicit CustomVectorType(double value) : value_(value) {}
  };

  struct CustomJacobianType
  {
    double jacobian_ = 0.0;
    explicit CustomJacobianType(double jacobian) : jacobian_(jacobian) {}
  };

  CustomScalarType l2_norm(CustomVectorType x) { return CustomScalarType{std::abs(x.value_)}; }

  bool local_newton_iteration(
      CustomVectorType& x, CustomVectorType residuum, CustomJacobianType jacobian)
  {
    if (jacobian.jacobian_ == 0.0) return false;
    x.value_ -= residuum.value_ / jacobian.jacobian_;
    return true;
  }

  TEST(CoreUtilsLocalNewtonTest, NewtonCustomType)
  {
    auto residuum_and_jacobian =
        [](const CustomVectorType& x) -> std::tuple<CustomVectorType, CustomJacobianType>
    {
      CustomVectorType residuum{
          3 * std::pow(x.value_, 3) + 2 * std ::pow(x.value_, 2) + 4 * x.value_ + 1};
      CustomJacobianType jacobian{9 * std::pow(x.value_, 2) + 4 * x.value_ + 4};
      return {residuum, jacobian};
    };

    CustomVectorType x_0{0.0};
    auto [x_with_jac, jacobian] = Core::Utils::solve_local_newton_and_return_jacobian(
        residuum_and_jacobian, x_0, CustomScalarType(1e-9));

    EXPECT_NEAR(x_with_jac.value_, -0.271887376775884, 1e-8);
    EXPECT_NEAR(jacobian.jacobian_, 3.577755203747107557, 1e-8);


    auto x = Core::Utils::solve_local_newton(residuum_and_jacobian, x_0, CustomScalarType(1e-9));
    EXPECT_NEAR(x.value_, -0.271887376775884, 1e-8);
  }
}  // namespace
FOUR_C_NAMESPACE_CLOSE
