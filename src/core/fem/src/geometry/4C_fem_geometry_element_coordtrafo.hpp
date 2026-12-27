// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_FEM_GEOMETRY_ELEMENT_COORDTRAFO_HPP
#define FOUR_C_FEM_GEOMETRY_ELEMENT_COORDTRAFO_HPP


#include "4C_config.hpp"

#include "4C_fem_general_cell_type_traits.hpp"
#include "4C_fem_general_utils_fem_shapefunctions.hpp"
#include "4C_fem_general_utils_interpolation.hpp"
#include "4C_fem_general_utils_local_connectivity_matrices.hpp"
#include "4C_fem_geometry_intersection_math.hpp"
#include "4C_fem_geometry_position_array.hpp"
#include "4C_linalg_gauss.hpp"
#include "4C_utils_local_newton.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <tuple>

FOUR_C_NAMESPACE_OPEN


namespace Core::Geo
{
  /*!
  \brief transforms a point in element coordinates to a point
         in current coordinates with respect to a given element
  \param element              (in)        : element
  \param xyze                 (in)        : nodal positions of element
  \param xsi                  (in)        : element coordinates
  \param x                    (out)       : position in physical coordinates (x, y, z)
  */
  template <FE::CellType distype, class V, class M, unsigned prob_dim>
  static inline void element_to_current_coordinates_t(
      const M& xyze, const V& xsi, Core::LinAlg::Matrix<prob_dim, 1>& x)
  {
    const int numNodes = Core::FE::num_nodes(distype);
    Core::LinAlg::Matrix<numNodes, 1> funct;

    Core::FE::shape_function<distype>(xsi, funct);

    // set to zero
    x.clear();
    for (int i = 0; i < numNodes; i++)
      for (unsigned j = 0; j < prob_dim; j++) x(j) += xyze(j, i) * funct(i);

    return;
  }

  /*!
  \brief transforms a point in element coordinates to a point
         in current coordinates with respect to a given element
  \param element              (in)        : element
  \param xyze                 (in)        : nodal positions of element
  \param xsi                  (in)        : element coordinates
  \param x                    (out)       : position in physical coordinates (x, y, z)
  */
  template <class V, class M, unsigned prob_dim>
  static inline void element_to_current_coordinates(
      const FE::CellType distype, const M& xyze, const V& xsi, Core::LinAlg::Matrix<prob_dim, 1>& x)
  {
    switch (distype)
    {
      case FE::CellType::line2:
        element_to_current_coordinates_t<FE::CellType::line2>(xyze, xsi, x);
        break;
      case FE::CellType::line3:
        element_to_current_coordinates_t<FE::CellType::line3>(xyze, xsi, x);
        break;
      case FE::CellType::tri3:
        element_to_current_coordinates_t<FE::CellType::tri3>(xyze, xsi, x);
        break;
      case FE::CellType::tri6:
        element_to_current_coordinates_t<FE::CellType::tri6>(xyze, xsi, x);
        break;
      case FE::CellType::quad4:
        element_to_current_coordinates_t<FE::CellType::quad4>(xyze, xsi, x);
        break;
      case FE::CellType::quad8:
        element_to_current_coordinates_t<FE::CellType::quad8>(xyze, xsi, x);
        break;
      case FE::CellType::quad9:
        element_to_current_coordinates_t<FE::CellType::quad9>(xyze, xsi, x);
        break;
      case FE::CellType::hex8:
        element_to_current_coordinates_t<FE::CellType::hex8>(xyze, xsi, x);
        break;
      case FE::CellType::hex20:
        element_to_current_coordinates_t<FE::CellType::hex20>(xyze, xsi, x);
        break;
      case FE::CellType::hex27:
        element_to_current_coordinates_t<FE::CellType::hex27>(xyze, xsi, x);
        break;
      case FE::CellType::tet4:
        element_to_current_coordinates_t<FE::CellType::tet4>(xyze, xsi, x);
        break;
      case FE::CellType::tet10:
        element_to_current_coordinates_t<FE::CellType::tet10>(xyze, xsi, x);
        break;
      case FE::CellType::wedge6:
        element_to_current_coordinates_t<FE::CellType::wedge6>(xyze, xsi, x);
        break;
      case FE::CellType::wedge15:
        element_to_current_coordinates_t<FE::CellType::wedge15>(xyze, xsi, x);
        break;
      case FE::CellType::pyramid5:
        element_to_current_coordinates_t<FE::CellType::pyramid5>(xyze, xsi, x);
        break;
      default:
        std::cout << Core::FE::cell_type_to_string(distype) << std::endl;
        FOUR_C_THROW("add your 3D distype to this switch!");
        break;
    }
    return;
  }

  /*!
   * @brief Distance outside of the parameter space of a cell type, in parameter coordinates
   *
   * @param xi Position in parameter space coordinates
   * @param celltype Cell type
   * @return The distance, zero or negative inside
   */
  template <class V>
  double parameter_space_violation(const V& xi, const FE::CellType celltype)
  {
    switch (celltype)
    {
      case FE::CellType::line2:
      case FE::CellType::line3:
        return std::abs(xi(0)) - 1.0;
      case FE::CellType::quad4:
      case FE::CellType::quad8:
      case FE::CellType::quad9:
        return std::max(std::abs(xi(0)), std::abs(xi(1))) - 1.0;
      case FE::CellType::tri3:
      case FE::CellType::tri6:
        return std::max({-xi(0), -xi(1), xi(0) + xi(1) - 1.0});
      case FE::CellType::hex8:
      case FE::CellType::hex20:
      case FE::CellType::hex27:
        return std::max({std::abs(xi(0)), std::abs(xi(1)), std::abs(xi(2))}) - 1.0;
      case FE::CellType::tet4:
      case FE::CellType::tet10:
        return std::max({-xi(0), -xi(1), -xi(2), xi(0) + xi(1) + xi(2) - 1.0});
      case FE::CellType::wedge6:
      case FE::CellType::wedge15:
        return std::max({-xi(0), -xi(1), xi(0) + xi(1) - 1.0, std::abs(xi(2)) - 1.0});
      case FE::CellType::pyramid5:
        return std::max({std::abs(xi(0)) - (1.0 - xi(2)), std::abs(xi(1)) - (1.0 - xi(2)), -xi(2),
            xi(2) - 1.0});
      default:
        FOUR_C_THROW("The parameter space violation is not implemented for cell type {}.",
            Core::FE::cell_type_to_string(celltype));
    }
  }

  /*!
   * @brief Whether a position lies within the parameter space of a cell type, up to a tolerance
   *
   * @param eleCoord Position in parameter space coordinates
   * @param distype Cell type
   * @return Whether the position lies inside
   */
  template <class V>
  bool check_position_within_element_parameter_space(const V& eleCoord, const FE::CellType distype)
  {
    return parameter_space_violation(eleCoord, distype) <= Core::Geo::TOL7;
  }

  /*!
   * @brief Element coordinates of a point in an element of the dimension of the space
   *
   * Newton's method from the element center. Nodes are taken relative to the first node and scaled
   * by the element size, so the tolerance is relative, also far away from the origin. Whether the
   * point lies inside follows from parameter_space_violation().
   *
   * @param xyze Nodal positions (at least dimension x number of nodes)
   * @param x Position in current coordinates
   * @return Element coordinates, std::nullopt if Newton did not converge (e.g., where the map
   * folds outside of the element)
   */
  template <FE::CellType celltype, class M1, class V3>
  [[nodiscard]] std::optional<Core::LinAlg::Matrix<Core::FE::dim<celltype>, 1>>
  current_to_volume_element_coordinates(const M1& xyze, const V3& x)
  {
    constexpr int dim = Core::FE::dim<celltype>;
    constexpr int num_nodes = Core::FE::num_nodes(celltype);
    constexpr double tolerance = 1.0e-12;
    constexpr unsigned max_iterations = 20;

    double size = 0.0;
    for (int i = 1; i < num_nodes; ++i)
    {
      double squared_distance = 0.0;
      for (int d = 0; d < dim; ++d) squared_distance += std::pow(xyze(d, i) - xyze(d, 0), 2);
      size = std::max(size, std::sqrt(squared_distance));
    }

    Core::LinAlg::Matrix<dim, num_nodes> xyze_scaled;
    Core::LinAlg::Matrix<dim, 1> x_scaled;
    for (int d = 0; d < dim; ++d)
    {
      for (int i = 0; i < num_nodes; ++i) xyze_scaled(d, i) = (xyze(d, i) - xyze(d, 0)) / size;
      x_scaled(d) = (x(d) - xyze(d, 0)) / size;
    }

    const auto residuum_and_jacobian = [&](const Core::LinAlg::Matrix<dim, 1>& xi)
    {
      Core::LinAlg::Matrix<num_nodes, 1> shape_functions;
      Core::FE::shape_function<celltype>(xi, shape_functions);
      Core::LinAlg::Matrix<dim, num_nodes> derivatives;
      Core::FE::shape_function_deriv1<celltype>(xi, derivatives);

      Core::LinAlg::Matrix<dim, 1> residuum;
      residuum.multiply(xyze_scaled, shape_functions);
      residuum.update(-1.0, x_scaled, 1.0);
      Core::LinAlg::Matrix<dim, dim> jacobian;
      jacobian.multiply_nt(xyze_scaled, derivatives);
      return std::make_tuple(residuum, jacobian);
    };

    const auto result = Core::Utils::solve_local_newton_with_status(residuum_and_jacobian,
        Core::FE::get_local_center_position<dim>(celltype), tolerance, max_iterations);
    if (!result.is_converged) return std::nullopt;
    return result.x;
  }

  /*!
   * @brief Element coordinates of a point in an element of the dimension of the space
   *
   * @param celltype Cell type of the element
   * @param xyze Nodal positions (at least dimension x number of nodes)
   * @param x Position in current coordinates
   * @return Element coordinates (zero beyond the element dimension), std::nullopt if Newton did
   * not converge
   */
  template <class M1, class V3>
  [[nodiscard]] std::optional<Core::LinAlg::Matrix<3, 1>> current_to_volume_element_coordinates(
      const FE::CellType celltype, const M1& xyze, const V3& x)
  {
    return Core::FE::cell_type_switch<Core::FE::LagrangeCellTypes>(celltype,
        [&](auto celltype_t) -> std::optional<Core::LinAlg::Matrix<3, 1>>
        {
          const auto xi = current_to_volume_element_coordinates<celltype_t()>(xyze, x);
          if (!xi) return std::nullopt;
          Core::LinAlg::Matrix<3, 1> xi_3d(Core::LinAlg::Initialization::zero);
          for (unsigned d = 0; d < Core::FE::dim<celltype_t()>; ++d) xi_3d(d) = (*xi)(d);
          return xi_3d;
        });
  }

  /*!
   * @brief Reference position of a point given in element coordinates of an element of the
   * dimension of the space
   *
   * @param element Element of cell type @p celltype
   * @param xi Element coordinates (at least the dimension of the element)
   * @return Position, zero beyond the element dimension
   */
  template <FE::CellType celltype, class V>
  [[nodiscard]] Core::LinAlg::Matrix<3, 1> element_to_reference_coordinates(
      const Core::Elements::Element& element, const V& xi)
  {
    Core::LinAlg::Matrix<3, Core::FE::num_nodes(celltype)> xyze;
    fill_initial_position_array<celltype, Core::FE::dim<celltype>>(&element, xyze);
    Core::LinAlg::Matrix<3, 1> x;
    element_to_current_coordinates_t<celltype>(xyze, xi, x);
    return x;
  }

  /*!
   * @brief Element coordinates of a point in an element of the dimension of the space, from the
   * reference positions of its nodes
   *
   * @param element Element of cell type @p celltype
   * @param x Position in reference coordinates, zero beyond the element dimension
   * @return Element coordinates, std::nullopt if Newton did not converge
   */
  template <FE::CellType celltype>
  [[nodiscard]] std::optional<Core::LinAlg::Matrix<Core::FE::dim<celltype>, 1>>
  reference_to_volume_element_coordinates(
      const Core::Elements::Element& element, const Core::LinAlg::Matrix<3, 1>& x)
  {
    Core::LinAlg::Matrix<3, Core::FE::num_nodes(celltype)> xyze;
    fill_initial_position_array<celltype, Core::FE::dim<celltype>>(&element, xyze);
    return current_to_volume_element_coordinates<celltype>(xyze, x);
  }

  /*!
   * @brief Element coordinates of a point in an element of the dimension of the space, from the
   * reference positions of its nodes
   *
   * @param element Element with a Lagrange cell type
   * @param x Position in reference coordinates, zero beyond the element dimension
   * @return Element coordinates (zero beyond the element dimension), std::nullopt if Newton did
   * not converge
   */
  [[nodiscard]] inline std::optional<Core::LinAlg::Matrix<3, 1>>
  reference_to_volume_element_coordinates(
      const Core::Elements::Element& element, const Core::LinAlg::Matrix<3, 1>& x)
  {
    return Core::FE::cell_type_switch<Core::FE::LagrangeCellTypes>(element.shape(),
        [&](auto celltype_t) -> std::optional<Core::LinAlg::Matrix<3, 1>>
        {
          const auto xi = reference_to_volume_element_coordinates<celltype_t()>(element, x);
          if (!xi) return std::nullopt;
          Core::LinAlg::Matrix<3, 1> xi_3d(Core::LinAlg::Initialization::zero);
          for (unsigned d = 0; d < Core::FE::dim<celltype_t()>; ++d) xi_3d(d) = (*xi)(d);
          return xi_3d;
        });
  }

  /*!
  \brief  updates the 3x2 Jacobian matrix for the computation of the
          surface element coordinates for a point in physical coordinates
  \param Jacobi               (in) :  Jacobi
  \param xsi                  (in) :  node in element coordinates (r, s)
  \param xyze_surfaceElement  (in) :  element nodal coordinates
  */
  template <FE::CellType distype, class M>
  static inline void update_jacobian_for_map3_to2(Core::LinAlg::Matrix<3, 2>& Jacobi,
      const Core::LinAlg::Matrix<2, 1>& xsi, const M& xyze_surfaceElement)
  {
    const int numNodes = Core::FE::num_nodes(distype);

    static Core::LinAlg::Matrix<2, numNodes> deriv1;
    Core::FE::shape_function_2d_deriv1(deriv1, xsi(0), xsi(1), distype);

    Jacobi.clear();
    for (int isd = 0; isd < 3; isd++)
      for (int jsd = 0; jsd < 2; jsd++)
        for (int inode = 0; inode < numNodes; inode++)
          Jacobi(isd, jsd) += xyze_surfaceElement(isd, inode) * deriv1(jsd, inode);

    return;
  }

  /*!
  \brief  updates the nonlinear equations for the computation of the
          surface element coordinates for a surface point in physical coordinates
  \param F                    (out):  right hand sied of Xp -X(r,s)
  \param xsi                  (in) :  node in element coordinates (r, s)
  \param x                    (in) :  node in physical coordinates
  \param xyze_surfaceElement  (in) :  element nodal coordinates
  */
  template <FE::CellType distype, class M>
  static inline void update_f_for_map3_to2(Core::LinAlg::Matrix<3, 1>& F,
      const Core::LinAlg::Matrix<2, 1>& xsi, const Core::LinAlg::Matrix<3, 1>& x,
      const M& xyze_surfaceElement)
  {
    const int numNodes = Core::FE::num_nodes(distype);
    Core::LinAlg::Matrix<numNodes, 1> funct;
    Core::FE::shape_function_2d(funct, xsi(0), xsi(1), distype);

    F.clear();
    for (int isd = 0; isd < 3; ++isd)
      for (int inode = 0; inode < numNodes; inode++)
        F(isd) += xyze_surfaceElement(isd, inode) * funct(inode);

    F -= x;
    return;
  }

  /*!
  \brief  updates the nonlinear equations for the computation of the
          surface element coordinates for a surface point in physical coordinates
  \param A                    (out):  system matrix
  \param Jacobi               (in) :  Jacobian matrix
  \param F                    (in) :  right hand sied of Xp -X(r,s)
  \param xsi                  (in) :  node in element coordinates (r, s)
  \param xyze_surfaceElement  (in) :  element nodal coordinates
  */
  template <FE::CellType distype, class M>
  static void update_a_for_map3_to2(Core::LinAlg::Matrix<2, 2>& A,
      const Core::LinAlg::Matrix<3, 2>& Jacobi, const Core::LinAlg::Matrix<3, 1>& F,
      const Core::LinAlg::Matrix<2, 1>& xsi, const M& xyze_surfaceElement)
  {
    const int numNodes = Core::FE::num_nodes(distype);
    static Core::LinAlg::Matrix<3, numNodes> deriv2;
    Core::FE::shape_function_2d_deriv2(deriv2, xsi(0), xsi(1), distype);

    // third order tensor 3 x 2 x 2 stored as 3x2 and 3x2 so 3x4
    static Core::LinAlg::Matrix<3, 4> tensor3order;
    tensor3order.clear();

    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 2; ++j)
        for (int k = 0; k < 2; ++k)
          for (int inode = 0; inode < numNodes; inode++)
            tensor3order(i, k * 2 + j) += xyze_surfaceElement(i, inode) * deriv2(j, inode);


    A.clear();
    for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j)
        for (int k = 0; k < 3; ++k)
          A(i, j) += Jacobi(k, i) * Jacobi(k, j) + F(k) * tensor3order(k, j * 2 + i);
  }

  /*!
  \brief compute element coordinates from a given point in the 3-dim physical space
         lies on a given surface element
  \param xyze_surfaceElement      (in) :  element nodal coordinates
  \param physCoord                (in) :  physical coordinates (x,y,z)
  \param eleCoord                 (in) :  element coordinates (r,s)
   */
  template <FE::CellType distype, class M>
  static void current_to_surface_element_coordinates_t(const M& xyze_surfaceElement,
      const Core::LinAlg::Matrix<3, 1>& physCoord, Core::LinAlg::Matrix<2, 1>& eleCoord)
  {
    eleCoord = Core::FE::get_local_center_position<2>(distype);

    const int maxiter = 20;
    int iter = 0;
    while (iter < maxiter)
    {
      iter++;

      // compute Jacobian, f and b
      static Core::LinAlg::Matrix<3, 2> Jacobi;
      static Core::LinAlg::Matrix<3, 1> F;
      update_jacobian_for_map3_to2<distype>(Jacobi, eleCoord, xyze_surfaceElement);
      update_f_for_map3_to2<distype>(F, eleCoord, physCoord, xyze_surfaceElement);
      static Core::LinAlg::Matrix<2, 1> b;
      b.clear();

      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j) b(i) -= Jacobi(j, i) * F(j);

      const double residual = b.norm2();
      if (residual < Core::Geo::TOL14)
      {
        break;
      }

      // compute system matrix A
      static Core::LinAlg::Matrix<2, 2> A;
      update_a_for_map3_to2<distype>(A, Jacobi, F, eleCoord, xyze_surfaceElement);

      static Core::LinAlg::Matrix<2, 1> dx;
      dx = 0.0;

      double det = Core::LinAlg::gauss_elimination<true, 2>(A, b, dx);

      if (fabs(det) < Core::Geo::TOL14)
      {
        break;
      }

      eleCoord += dx;
    }

    return;
  }

  /*!
  \brief compute element coordinates from a given point in the 3-dim physical space
         lies on a given line element
  \param xyze_lineElement         (in) :  element nodal coordinates
  \param physCoord                (in) :  physical coordinates (x,y,z)
  \param eleCoord                 (in) :  element coordinates (r)
   */
  template <class M>
  static void current_to_surface_element_coordinates(const FE::CellType distype,
      const M& xyze_surfaceElement, const Core::LinAlg::Matrix<3, 1>& physCoord,
      Core::LinAlg::Matrix<2, 1>& eleCoord)
  {
    switch (distype)
    {
      case FE::CellType::quad4:
        current_to_surface_element_coordinates_t<FE::CellType::quad4>(
            xyze_surfaceElement, physCoord, eleCoord);
        break;
      case FE::CellType::quad8:
        current_to_surface_element_coordinates_t<FE::CellType::quad8>(
            xyze_surfaceElement, physCoord, eleCoord);
        break;
      case FE::CellType::quad9:
        current_to_surface_element_coordinates_t<FE::CellType::quad9>(
            xyze_surfaceElement, physCoord, eleCoord);
        break;
      case FE::CellType::tri3:
        current_to_surface_element_coordinates_t<FE::CellType::tri3>(
            xyze_surfaceElement, physCoord, eleCoord);
        break;
      case FE::CellType::tri6:
        current_to_surface_element_coordinates_t<FE::CellType::tri6>(
            xyze_surfaceElement, physCoord, eleCoord);
        break;
      default:
        FOUR_C_THROW("please add your surface element type here");
        break;
    }
  }

  /*!
  \brief compute element coordinates from a given point
         in the 3-dim physical space lies on a given line element
  \param xyze_lineElement         (in) :  element nodal coordinates
  \param physCoord                (in) :  physical coordinates (x,y,z)
  \param eleCoord                 (in) :  element coordinates (r)
   */
  template <FE::CellType distype, class M>
  static void current_to_line_element_coordinates_t(const M& xyze_lineElement,
      const Core::LinAlg::Matrix<3, 1>& physCoord, Core::LinAlg::Matrix<1, 1>& eleCoord)
  {
    const int numNodes = Core::FE::num_nodes(distype);

    const int maxiter = 20;
    int iter = 0;
    double residual = 1.0;

    eleCoord = Core::FE::get_local_center_position<1>(distype);

    while (residual > Core::Geo::TOL13)
    {
      iter++;

      // determine shapefunction, 1. and 2. derivative at current solutiom
      static Core::LinAlg::Matrix<numNodes, 1> funct;
      Core::FE::shape_function_1d(funct, eleCoord(0), distype);

      static Core::LinAlg::Matrix<1, numNodes> deriv1;
      Core::FE::shape_function_1d_deriv1(deriv1, eleCoord(0), distype);

      static Core::LinAlg::Matrix<1, numNodes> deriv2;
      Core::FE::shape_function_1d_deriv2(deriv2, eleCoord(0), distype);

      // compute nonlinear system
      static Core::LinAlg::Matrix<3, 1> F;
      // compute first derivative of r
      static Core::LinAlg::Matrix<3, 1> F_deriv1;
      // compute first derivative of r
      static Core::LinAlg::Matrix<3, 1> F_deriv2;

      F.clear();
      F_deriv1.clear();
      F_deriv2.clear();

      for (int i = 0; i < 3; i++)
        for (int inode = 0; inode < numNodes; inode++)
        {
          F(i) += xyze_lineElement(i, inode) * funct(inode);
          F_deriv1(i) += xyze_lineElement(i, inode) * deriv1(0, inode);
          F_deriv2(i) += xyze_lineElement(i, inode) * deriv2(0, inode);
        }

      F -= physCoord;

      // determine system matrix A and rhs b
      double A = 0.0;
      double b = 0.0;
      // update system matrix A and rhs b
      for (int i = 0; i < 3; i++)
      {
        A += F(i) * F_deriv2(i) + F_deriv1(i) * F_deriv1(i);
        b += F_deriv1(i) * F(i);
      }

      if (fabs(A) < Core::Geo::TOL14)
      {
        // printf("A is equal to zero 0");
        break;
      }
      // solve scalar linear equation  Delta_x = -b/A
      eleCoord(0) += (-1) * b / A;

      if (iter >= maxiter || fabs(eleCoord(0)) > Core::Geo::TOLPLUS8) break;

      residual = fabs(b);
    }
  }

  /*!
  \brief compute element coordinates from a given point in the 3-dim physical space lies on a given
  line element
  */
  template <class M>
  static void current_to_line_element_coordinates(const FE::CellType distype,
      const M& xyze_lineElement, const Core::LinAlg::Matrix<3, 1>& physCoord,
      Core::LinAlg::Matrix<1, 1>& eleCoord)
  {
    switch (distype)
    {
      case FE::CellType::line2:
        current_to_line_element_coordinates_t<FE::CellType::line2>(
            xyze_lineElement, physCoord, eleCoord);
        break;
      case FE::CellType::line3:
        current_to_line_element_coordinates_t<FE::CellType::line3>(
            xyze_lineElement, physCoord, eleCoord);
        break;
      default:
        FOUR_C_THROW("please add your line element type here");
        break;
    }
  }

  /*!
  \brief transforms a point in global coordinates into local element coordinates

  \param xyze (in) : global coordinates of the element nodes
  \param x (out) : global coordinates of the point
  \param xsi (in) : local element coordinates of the point (parameter space)
  */
  template <Core::FE::CellType distype>
  static bool compute_local_coordinates(
      Core::LinAlg::Matrix<Core::FE::dim<distype>, Core::FE::num_nodes(distype)>& xyze,
      Core::LinAlg::Matrix<Core::FE::dim<distype>, 1>& x,
      Core::LinAlg::Matrix<Core::FE::dim<distype>, 1>& xsi)
  {
    bool inelement = true;

    const int numDim = Core::FE::dim<distype>;
    const int numNodes = Core::FE::num_nodes(distype);

    const int maxiter = 20;
    double residual = 1.0;

    Core::LinAlg::Matrix<numDim, numDim> A(Core::LinAlg::Initialization::zero);
    Core::LinAlg::Matrix<numDim, numDim> A_inv(Core::LinAlg::Initialization::zero);

    Core::LinAlg::Matrix<numDim, 1> b(Core::LinAlg::Initialization::zero);
    Core::LinAlg::Matrix<numDim, 1> dx(Core::LinAlg::Initialization::zero);

    // initialize != 0
    dx(0) = 1.0;

    Core::LinAlg::Matrix<numNodes, 1> funct(Core::LinAlg::Initialization::zero);
    Core::LinAlg::Matrix<numDim, numNodes> deriv1(Core::LinAlg::Initialization::zero);

    xsi = Core::FE::get_local_center_position<numDim>(distype);

    // update rhs b= -(x(xi)-x_point)
    Core::FE::shape_function<distype>(xsi, funct);

    // newton loop
    int iter = 0;
    while (residual > Core::Geo::TOL12 or dx.Norm2() > Core::Geo::TOL12)
    {
      Core::FE::shape_function_deriv1<distype>(xsi, deriv1);

      // get the jacobian
      A.clear();
      for (int isd = 0; isd < numDim; ++isd)
        for (int jsd = 0; jsd < numDim; ++jsd)
          for (int inode = 0; inode < numNodes; ++inode)
            A(isd, jsd) += xyze(isd, inode) * deriv1(jsd, inode);

      const double det = A_inv.invert(A);

      if (fabs(det) < Core::Geo::TOL14)
      {
        FOUR_C_THROW("determinant is near zero {}", det);
      }

      // update rhs b= -(x(xi)-x_point)
      Core::FE::shape_function<distype>(xsi, funct);
      for (int isd = 0; isd < numDim; ++isd)
      {
        b(isd) = x(isd);
        for (int inode = 0; inode < numNodes; ++inode) b(isd) -= xyze(isd, inode) * funct(inode);
      }

      // update of local coordinates
      dx.clear();
      dx.multiply(A_inv, b);
      for (int i = 0; i < numDim; i++) xsi(i, 0) += dx(i);

      residual = b.Norm2();
      iter++;

      if (iter >= maxiter || xsi.Norm2() > Core::Geo::TOLPLUS8)
      {
        inelement = false;
        break;
      }
    }

    inelement = checkPositionWithinElementParameterSpace(xsi, distype);

    return inelement;
  }

}  // namespace Core::Geo


FOUR_C_NAMESPACE_CLOSE

#endif
