// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_MORTAR_CALC_UTILS_HPP
#define FOUR_C_MORTAR_CALC_UTILS_HPP

/*----------------------------------------------------------------------*
 | Header                                                   farah 01/14 |
 *----------------------------------------------------------------------*/
#include "4C_config.hpp"

#include "4C_fem_general_utils_fem_shapefunctions.hpp"
#include "4C_linalg_serialdensevector.hpp"
#include "4C_mortar_element.hpp"
#include "4C_mortar_node.hpp"

FOUR_C_NAMESPACE_OPEN

/*----------------------------------------------------------------------*
 | Utils                                                    farah 01/14 |
 *----------------------------------------------------------------------*/
namespace Mortar
{
  class Element;
  class Node;

  namespace Utils
  {
    /*----------------------------------------------------------------------*
     |  Get global coords for given local coords                 farah 01/14|
     *----------------------------------------------------------------------*/
    template <Core::FE::CellType distype>
    bool local_to_global(
        const Mortar::Element& ele, const double* xi, double* globcoord, int inttype)
    {
      // check input
      if (!xi) FOUR_C_THROW("ERROR: local_to_global called with xi=nullptr");
      if (!globcoord) FOUR_C_THROW("ERROR: local_to_global called with globcoord=nullptr");

      static constexpr int n = Core::FE::num_nodes(distype);
      static constexpr int ndim = Core::FE::dim<distype> + 1;

      const Core::Nodes::Node* const* mynodes = ele.nodes();
      if (!mynodes) FOUR_C_THROW("ERROR: local_to_global: Null pointer!");

      std::fill(globcoord, globcoord + ndim, 0.0);

      //===========================================
      // Basic value
      switch (inttype)
      {
        case 0:
        {
          Core::LinAlg::Matrix<n, 1> val;
          switch (ndim)
          {
            case 2:
            {
              switch (distype)
              {
                case Core::FE::CellType::nurbs2:
                case Core::FE::CellType::nurbs3:
                {
                  Core::LinAlg::SerialDenseVector auxval(n);
                  Core::LinAlg::SerialDenseMatrix auxderiv(n, 1);
                  ele.evaluate_shape(xi, auxval, auxderiv, ele.num_node());

                  for (int i = 0; i < n; ++i) val(i) = auxval(i);

                  break;
                }
                default:
                {
                  Core::FE::shape_function_1d(val, xi[0], distype);
                  break;
                }
              }
              break;
            }
            case 3:
            {
              switch (distype)
              {
                case Core::FE::CellType::nurbs4:
                case Core::FE::CellType::nurbs8:
                case Core::FE::CellType::nurbs9:
                {
                  Core::LinAlg::SerialDenseVector auxval(n);
                  Core::LinAlg::SerialDenseMatrix auxderiv(n, 2);
                  ele.evaluate_shape(xi, auxval, auxderiv, ele.num_node());

                  for (int i = 0; i < n; ++i) val(i) = auxval(i);

                  break;
                }
                default:
                {
                  Core::FE::shape_function_2d(val, xi[0], xi[1], distype);
                  break;
                }
              }

              break;
            }
            default:
            {
              FOUR_C_THROW("Wrong Dimension");
            }
          }

          for (int i = 0; i < n; ++i)
          {
            const Node* mymrtrnode = static_cast<const Node*>(mynodes[i]);
            FOUR_C_ASSERT(mymrtrnode, "ERROR: local_to_global: Null pointer!");

            for (int j = 0; j < ndim; ++j)
            {
              // use shape function values for interpolation
              globcoord[j] += val(i) * mymrtrnode->xspatial()[j];
            }
          }
          break;
        }
        //===========================================
        // First Derivation (xi)
        case 1:
        {
          Core::LinAlg::Matrix<ndim - 1, n> deriv1;

          switch (ndim)
          {
            case 2:
            {
              switch (distype)
              {
                case Core::FE::CellType::nurbs2:
                case Core::FE::CellType::nurbs3:
                {
                  Core::LinAlg::SerialDenseVector auxval(n);
                  Core::LinAlg::SerialDenseMatrix auxderiv(n, 1);
                  ele.evaluate_shape(xi, auxval, auxderiv, ele.num_node());

                  for (int i = 0; i < n; ++i) deriv1(0, i) = auxderiv(i, 0);

                  break;
                }
                default:
                {
                  Core::FE::shape_function_1d_deriv1(deriv1, xi[0], distype);
                  break;
                }
              }

              break;
            }
            case 3:
            {
              switch (distype)
              {
                case Core::FE::CellType::nurbs4:
                case Core::FE::CellType::nurbs8:
                case Core::FE::CellType::nurbs9:
                {
                  Core::LinAlg::SerialDenseVector auxval(n);
                  Core::LinAlg::SerialDenseMatrix auxderiv(n, 2);
                  ele.evaluate_shape(xi, auxval, auxderiv, ele.num_node());

                  for (int i = 0; i < n; ++i) deriv1(0, i) = auxderiv(i, 0);

                  break;
                }
                default:
                {
                  Core::FE::shape_function_2d_deriv1(deriv1, xi[0], xi[1], distype);
                  break;
                }
              }

              break;
            }
            default:
            {
              FOUR_C_THROW("Wrong Dimension");
              break;
            }
          }
          for (int i = 0; i < n; ++i)
          {
            const Node* mymrtrnode = static_cast<const Node*>(mynodes[i]);
            FOUR_C_ASSERT(mymrtrnode, "ERROR: local_to_global: Null pointer!");

            for (int j = 0; j < ndim; ++j)
            {
              // use shape function values for interpolation
              globcoord[j] += deriv1(0, i) * mymrtrnode->xspatial()[j];
            }
          }
          break;
        }
        //===========================================
        // Second Derivation (eta)
        case 2:
        {
          Core::LinAlg::Matrix<ndim - 1, n> deriv2(Core::LinAlg::Initialization::zero);
          switch (ndim)
          {
            case 2:
            {
              switch (distype)
              {
                case Core::FE::CellType::nurbs2:
                case Core::FE::CellType::nurbs3:
                {
                  Core::LinAlg::SerialDenseVector auxval(n);
                  Core::LinAlg::SerialDenseMatrix auxderiv(n, 1);
                  ele.evaluate_shape(xi, auxval, auxderiv, ele.num_node());

                  for (int i = 0; i < n; ++i) deriv2(0, i) = auxderiv(i, 0);

                  break;
                }
                default:
                {
                  Core::FE::shape_function_1d_deriv1(deriv2, xi[0], distype);
                  break;
                }
              }

              break;
            }
            case 3:
            {
              switch (distype)
              {
                case Core::FE::CellType::nurbs4:
                case Core::FE::CellType::nurbs8:
                case Core::FE::CellType::nurbs9:
                {
                  Core::LinAlg::SerialDenseVector auxval(n);
                  Core::LinAlg::SerialDenseMatrix auxderiv(n, 2);
                  ele.evaluate_shape(xi, auxval, auxderiv, ele.num_node());

                  for (int i = 0; i < n; ++i) deriv2(1, i) = auxderiv(i, 1);

                  break;
                }
                default:
                {
                  Core::FE::shape_function_2d_deriv1(deriv2, xi[0], xi[1], distype);
                  break;
                }
              }

              break;
            }
            default:
            {
              FOUR_C_THROW("Wrong Dimension");
            }
          }

          for (int i = 0; i < n; ++i)
          {
            const Node* mymrtrnode = static_cast<const Node*>(mynodes[i]);
            FOUR_C_ASSERT(mymrtrnode, "ERROR: local_to_global: Null pointer!");

            if constexpr (ndim > 2)
            {
              for (int j = 0; j < ndim; ++j)
              {
                // use shape function values for interpolation
                globcoord[j] += deriv2(1, i) * mymrtrnode->xspatial()[j];
              }
            }
            else
              FOUR_C_THROW("Not implemented.");
          }
          break;
        }
        default:
        {
          FOUR_C_THROW("ERROR: Invalid interpolation type requested, only 0,1,2!");
        }
      }
      return true;
    };

  }  // namespace Utils
}  // namespace Mortar



FOUR_C_NAMESPACE_CLOSE

#endif
