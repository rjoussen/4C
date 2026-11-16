// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_fem_geometry_interpolation_weights.hpp"

#include "4C_fem_geometry_delaunay_triangulation.hpp"
#include "4C_utils_exceptions.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

FOUR_C_NAMESPACE_OPEN

namespace
{
  /*!
   * @brief Closest point on a simplex
   *
   * @param vertices Vertices of the simplex
   * @param target Target point
   * @return Barycentric coordinates of the closest point to @p target
   */
  template <unsigned dim, std::size_t n>
  std::array<double, n> closest_point_on_simplex(
      const std::array<Core::LinAlg::Matrix<dim, 1>, n>& vertices,
      const Core::LinAlg::Matrix<dim, 1>& target)
  {
    if constexpr (n == 1)
      return {1.0};
    else
    {
      Core::LinAlg::Matrix<dim, n - 1> edges;
      for (unsigned k = 0; k + 1 < n; ++k)
        for (unsigned d = 0; d < dim; ++d) edges(d, k) = vertices[k + 1](d) - vertices[0](d);
      Core::LinAlg::Matrix<dim, 1> offset(target);
      offset.update(-1.0, vertices[0], 1.0);
      Core::LinAlg::Matrix<n - 1, n - 1> gram;
      gram.multiply_tn(edges, edges);
      gram.invert();
      Core::LinAlg::Matrix<n - 1, 1> edges_times_offset;
      edges_times_offset.multiply_tn(edges, offset);
      Core::LinAlg::Matrix<n - 1, 1> projection;
      projection.multiply(gram, edges_times_offset);

      std::array<double, n> coordinates;
      coordinates[0] = 1.0;
      for (unsigned k = 0; k + 1 < n; ++k)
      {
        coordinates[k + 1] = projection(k);
        coordinates[0] -= projection(k);
      }
      if (std::ranges::all_of(coordinates, [](double c) { return c >= 0.0; })) return coordinates;

      // otherwise, the closest point lies on a facet of the simplex
      double closest_distance = std::numeric_limits<double>::infinity();
      for (unsigned skipped = 0; skipped < n; ++skipped)
      {
        std::array<Core::LinAlg::Matrix<dim, 1>, n - 1> facet;
        for (unsigned k = 0, j = 0; k < n; ++k)
          if (k != skipped) facet[j++] = vertices[k];
        const std::array<double, n - 1> facet_coordinates = closest_point_on_simplex(facet, target);

        Core::LinAlg::Matrix<dim, 1> difference(target);
        for (unsigned k = 0; k + 1 < n; ++k)
          difference.update(-facet_coordinates[k], facet[k], 1.0);
        if (difference.norm2() >= closest_distance) continue;
        closest_distance = difference.norm2();
        for (unsigned k = 0, j = 0; k < n; ++k)
          coordinates[k] = (k == skipped) ? 0.0 : facet_coordinates[j++];
      }
      return coordinates;
    }
  }
}  // namespace

template <unsigned dim>
std::size_t Core::Geometry::closest_point(std::span<const Core::LinAlg::Matrix<dim, 1>> points,
    const Core::LinAlg::Matrix<dim, 1>& target)
{
  const auto distance = [&](const Core::LinAlg::Matrix<dim, 1>& point)
  {
    Core::LinAlg::Matrix<dim, 1> difference(point);
    difference.update(-1.0, target, 1.0);
    return difference.norm2();
  };
  return std::ranges::min_element(points, {}, distance) - points.begin();
}


template <unsigned dim>
Core::Geometry::DelaunayInterpolation<dim>::DelaunayInterpolation(
    std::vector<Core::LinAlg::Matrix<dim, 1>> points)
    : points_(std::move(points))
{
  std::vector<Point<dim>> coordinates(points_.size());
  for (std::size_t i = 0; i < points_.size(); ++i)
    for (unsigned d = 0; d < dim; ++d) coordinates[i][d] = points_[i](d);

  // the triangulation of cospherical points (e.g., on a grid) can contain flat simplices
  constexpr double flatness_tolerance = 1.0e-10;
  for (const auto& simplex : delaunay_triangulation(std::span<const Point<dim>>(coordinates)))
  {
    Simplex prepared;
    double edge_length_product = 1.0;
    for (unsigned k = 0; k <= dim; ++k) prepared.points[k] = simplex[k];
    for (unsigned k = 0; k < dim; ++k)
    {
      double squared_length = 0.0;
      for (unsigned d = 0; d < dim; ++d)
      {
        prepared.inverse_edges(d, k) = coordinates[simplex[k + 1]][d] - coordinates[simplex[0]][d];
        squared_length += prepared.inverse_edges(d, k) * prepared.inverse_edges(d, k);
      }
      edge_length_product *= std::sqrt(squared_length);
    }
    if (std::abs(prepared.inverse_edges.determinant()) <= flatness_tolerance * edge_length_product)
      continue;
    prepared.inverse_edges.invert();
    simplices_.push_back(prepared);
  }

  // facets of a single simplex lie on the hull (those of skipped flat simplices lie inside)
  std::map<std::array<int, dim>, int> facet_count;
  for (const Simplex& simplex : simplices_)
  {
    for (unsigned skipped = 0; skipped <= dim; ++skipped)
    {
      std::array<int, dim> facet;
      for (unsigned k = 0, j = 0; k <= dim; ++k)
        if (k != skipped) facet[j++] = simplex.points[k];
      std::ranges::sort(facet);
      ++facet_count[facet];
    }
  }
  for (const auto& [facet, count] : facet_count)
    if (count == 1) hull_facets_.push_back(facet);
}

template <unsigned dim>
std::vector<Core::Geometry::PointWeight> Core::Geometry::DelaunayInterpolation<dim>::weights(
    const Core::LinAlg::Matrix<dim, 1>& target) const
{
  if (std::vector<PointWeight> barycentric = barycentric_weights(target); !barycentric.empty())
    return barycentric;
  // points without a triangulation (all simplices flat) have no hull
  if (hull_facets_.empty())
    return {{.point = static_cast<int>(closest_point<dim>(points_, target)), .weight = 1.0}};
  return hull_projection_weights(target);
}

template <unsigned dim>
std::vector<Core::Geometry::PointWeight>
Core::Geometry::DelaunayInterpolation<dim>::barycentric_weights(
    const Core::LinAlg::Matrix<dim, 1>& target) const
{
  constexpr double tolerance = 1.0e-10;
  for (const Simplex& simplex : simplices_)
  {
    Core::LinAlg::Matrix<dim, 1> offset(target);
    offset.update(-1.0, points_[simplex.points[0]], 1.0);
    Core::LinAlg::Matrix<dim, 1> coordinates;
    coordinates.multiply(simplex.inverse_edges, offset);

    std::array<double, dim + 1> barycentric;
    barycentric[0] = 1.0;
    for (unsigned k = 0; k < dim; ++k)
    {
      barycentric[k + 1] = coordinates(k);
      barycentric[0] -= coordinates(k);
    }
    if (std::ranges::any_of(barycentric, [](double b) { return b < -tolerance; })) continue;

    std::vector<PointWeight> weights;
    double sum = 0.0;
    for (unsigned k = 0; k <= dim; ++k)
    {
      weights.push_back({.point = simplex.points[k], .weight = std::max(barycentric[k], 0.0)});
      sum += weights.back().weight;
    }
    for (PointWeight& weight : weights) weight.weight /= sum;
    std::ranges::sort(weights, {}, &PointWeight::point);
    return weights;
  }
  return {};
}

template <unsigned dim>
std::vector<Core::Geometry::PointWeight>
Core::Geometry::DelaunayInterpolation<dim>::hull_projection_weights(
    const Core::LinAlg::Matrix<dim, 1>& target) const
{
  std::vector<PointWeight> weights;
  double closest_distance = std::numeric_limits<double>::infinity();
  for (const std::array<int, dim>& facet : hull_facets_)
  {
    std::array<Core::LinAlg::Matrix<dim, 1>, dim> vertices;
    for (unsigned k = 0; k < dim; ++k) vertices[k] = points_[facet[k]];
    const std::array<double, dim> coordinates = closest_point_on_simplex(vertices, target);

    Core::LinAlg::Matrix<dim, 1> offset(target);
    for (unsigned k = 0; k < dim; ++k) offset.update(-coordinates[k], vertices[k], 1.0);
    if (offset.norm2() >= closest_distance) continue;

    closest_distance = offset.norm2();
    weights.clear();
    for (unsigned k = 0; k < dim; ++k)
      weights.push_back({.point = facet[k], .weight = coordinates[k]});
  }
  return weights;
}

template std::size_t Core::Geometry::closest_point<2>(
    std::span<const Core::LinAlg::Matrix<2, 1>>, const Core::LinAlg::Matrix<2, 1>&);
template std::size_t Core::Geometry::closest_point<3>(
    std::span<const Core::LinAlg::Matrix<3, 1>>, const Core::LinAlg::Matrix<3, 1>&);
template class Core::Geometry::DelaunayInterpolation<2>;
template class Core::Geometry::DelaunayInterpolation<3>;

FOUR_C_NAMESPACE_CLOSE
