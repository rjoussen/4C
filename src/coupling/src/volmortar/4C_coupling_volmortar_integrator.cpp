// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_coupling_volmortar_integrator.hpp"

#include "4C_comm_mpi_utils.hpp"
#include "4C_coupling_volmortar_cell.hpp"
#include "4C_coupling_volmortar_defines.hpp"
#include "4C_coupling_volmortar_shape.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_fem_general_utils_integration.hpp"
#include "4C_fem_geometry_element_coordtrafo.hpp"
#include "4C_linalg_serialdensematrix.hpp"
#include "4C_linalg_serialdensevector.hpp"
#include "4C_linalg_sparsematrix.hpp"
#include "4C_mortar_coupling3d_classes.hpp"

#include <Teuchos_StandardParameterEntryValidators.hpp>

FOUR_C_NAMESPACE_OPEN

namespace
{
  //! allowed Core::Geo::parameter_space_violation() of points inside an element
  constexpr double parameter_space_tolerance = 1.0e-5;
}  // namespace


/*----------------------------------------------------------------------*
 |  ctor (public)                                            farah 02/15|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source>
Coupling::VolMortar::VolMortarIntegratorEleBased<distype_source>::VolMortarIntegratorEleBased(
    Teuchos::ParameterList& params)
{
  // get type of quadratic modification
  dualquad_ = Teuchos::getIntegralValue<DualQuad>(params, "DUALQUAD");

  // get type of quadratic modification
  shape_ = Teuchos::getIntegralValue<Shapefcn>(params, "SHAPEFCN");
}

/*----------------------------------------------------------------------*
 |  Initialize gauss points for ele-based integration        farah 02/15|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source>
void Coupling::VolMortar::VolMortarIntegratorEleBased<distype_source>::initialize_gp()
{
  // init shape of integration domain
  Core::FE::CellType intshape = distype_source;

  //*******************************
  // choose Gauss rule accordingly
  //*******************************
  switch (intshape)
  {
    //*******************************
    //               2D
    //*******************************
    case Core::FE::CellType::tri3:
    {
      Core::FE::GaussRule2D mygaussrule = Core::FE::GaussRule2D::tri_7point;

      const Core::FE::IntegrationPoints2D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 2);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::tri6:
    {
      Core::FE::GaussRule2D mygaussrule = Core::FE::GaussRule2D::tri_12point;

      const Core::FE::IntegrationPoints2D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 2);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::quad4:
    {
      Core::FE::GaussRule2D mygaussrule = Core::FE::GaussRule2D::quad_64point;

      const Core::FE::IntegrationPoints2D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 2);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::quad8:
    {
      Core::FE::GaussRule2D mygaussrule = Core::FE::GaussRule2D::quad_64point;

      const Core::FE::IntegrationPoints2D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 2);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::quad9:
    {
      Core::FE::GaussRule2D mygaussrule = Core::FE::GaussRule2D::quad_64point;

      const Core::FE::IntegrationPoints2D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 2);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    //*******************************
    //               3D
    //*******************************
    case Core::FE::CellType::tet4:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::tet_45point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::tet10:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::tet_45point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::hex8:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::hex_27point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::hex20:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::hex_125point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::hex27:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::hex_125point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::pyramid5:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::pyramid_8point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    //*******************************
    //            Default
    //*******************************
    default:
    {
      FOUR_C_THROW("ERROR: VolMortarIntegrator: This element type is not implemented!");
      break;
    }
  }  // switch(eletype)

  return;
}

/*----------------------------------------------------------------------*
 |  Initialize gauss points for ele-based integration        farah 02/15|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source>
void Coupling::VolMortar::VolMortarIntegratorEleBased<distype_source>::integrate_ele_based_3d(
    Core::Elements::Element& source_ele, std::vector<int>& foundeles, Core::LinAlg::SparseMatrix& D,
    Core::LinAlg::SparseMatrix& M, const Core::FE::Discretization& Adis,
    const Core::FE::Discretization& Bdis, int dofseta, int dofsetb,
    const Core::LinAlg::Map& PAB_dofrowmap, const Core::LinAlg::Map& PAB_dofcolmap)
{
  //**********************************************************************
  // loop over all Gauss points for integration
  //**********************************************************************
  for (int gp = 0; gp < ngp_; ++gp)
  {
    // coordinates and weight
    Core::LinAlg::Matrix<3, 1> eta(Core::LinAlg::Initialization::zero);
    for (int d = 0; d < ndim_; ++d) eta(d) = coords_(gp, d);

    double wgt = weights_[gp];
    double jac = 0.0;
    Core::LinAlg::Matrix<3, 1> globgp(Core::LinAlg::Initialization::zero);

    // quantities for eval. outside gp
    double gpdist = 1.0e12;
    int gpid = -1;  // no converged candidate yet
    Core::LinAlg::Matrix<3, 1> AuxXi(Core::LinAlg::Initialization::zero);

    // evaluate the integration cell Jacobian
    jac = Utils::jacobian<distype_source>(eta.data(), source_ele);

    // get global Gauss point coordinates
    globgp = Core::Geo::element_to_reference_coordinates<distype_source>(source_ele, eta);

    // map gp into A and B para space
    const auto Axi =
        Core::Geo::reference_to_volume_element_coordinates<distype_source>(source_ele, globgp);
    FOUR_C_ASSERT_ALWAYS(Axi, "Evaluation of element coordinates not converged!");

    // loop over beles
    for (int found = 0; found < (int)foundeles.size(); ++found)
    {
      // get target element
      Core::Elements::Element* Bele = Bdis.g_element(foundeles[found]);
      Core::FE::CellType shape = Bele->shape();

      bool proj = false;

      switch (shape)
      {
        //************************************************
        //                    2D
        //************************************************
        case Core::FE::CellType::tri3:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::tri3>(source_ele, Bele,
              foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_, shape_, D,
              M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::tri6:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::tri6>(source_ele, Bele,
              foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_, shape_, D,
              M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::quad4:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::quad4>(source_ele,
              Bele, foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_,
              shape_, D, M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::quad8:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::quad8>(source_ele,
              Bele, foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_,
              shape_, D, M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::quad9:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::quad9>(source_ele,
              Bele, foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_,
              shape_, D, M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);
          break;
        }
        //************************************************
        //                    3D
        //************************************************
        case Core::FE::CellType::hex8:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::hex8>(source_ele, Bele,
              foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_, shape_, D,
              M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::hex20:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::hex20>(source_ele,
              Bele, foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_,
              shape_, D, M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::hex27:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::hex27>(source_ele,
              Bele, foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_,
              shape_, D, M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::tet4:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::tet4>(source_ele, Bele,
              foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_, shape_, D,
              M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::tet10:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::tet10>(source_ele,
              Bele, foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_,
              shape_, D, M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        case Core::FE::CellType::pyramid5:
        {
          proj = vol_mortar_ele_based_gp<distype_source, Core::FE::CellType::pyramid5>(source_ele,
              Bele, foundeles, found, gpid, jac, wgt, gpdist, *Axi, AuxXi, globgp, dualquad_,
              shape_, D, M, Adis, Bdis, dofseta, dofsetb, PAB_dofrowmap, PAB_dofcolmap);

          break;
        }
        default:
        {
          FOUR_C_THROW("ERROR: unknown shape!");
          break;
        }
      }

      // if gp evaluated break ele loop
      if (proj == true)
        break;
      else
        continue;
    }  // beles
  }  // end gp loop
}


/*----------------------------------------------------------------------*
 |  possible elements for ele-based integration              farah 02/15|
 *----------------------------------------------------------------------*/
template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::quad4>;
template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::quad8>;
template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::quad9>;

template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::tri3>;
template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::tri6>;

template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::hex8>;
template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::hex20>;
template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::hex27>;

template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::tet4>;
template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::tet10>;

template class Coupling::VolMortar::VolMortarIntegratorEleBased<Core::FE::CellType::pyramid5>;


/*----------------------------------------------------------------------*
 |  gp evaluation                                            farah 02/15|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
bool Coupling::VolMortar::vol_mortar_ele_based_gp(Core::Elements::Element& source_ele,
    Core::Elements::Element* target_ele, std::vector<int>& foundeles, int& found, int& gpid,
    double& jac, double& wgt, double& gpdist,
    const Core::LinAlg::Matrix<Core::FE::dim<distype_source>, 1>& Axi,
    Core::LinAlg::Matrix<3, 1>& AuxXi, const Core::LinAlg::Matrix<3, 1>& globgp, DualQuad& dq,
    Shapefcn& shape, Core::LinAlg::SparseMatrix& D, Core::LinAlg::SparseMatrix& M,
    const Core::FE::Discretization& Adis, const Core::FE::Discretization& Bdis, int dofseta,
    int dofsetb, const Core::LinAlg::Map& PAB_dofrowmap, const Core::LinAlg::Map& PAB_dofcolmap)
{
  //! nsource_: number of source element nodes
  static const int nsource_ = Core::FE::num_nodes(distype_source);

  //! ntarget_: number of target element nodes
  static const int ntarget_ = Core::FE::num_nodes(distype_target);

  // create empty vectors for shape fct. evaluation
  Core::LinAlg::Matrix<nsource_, 1> source_val_A;
  Core::LinAlg::Matrix<ntarget_, 1> target_val_A;
  Core::LinAlg::Matrix<nsource_, 1> lmval_A;

  constexpr int dim_target = Core::FE::dim<distype_target>;
  const auto target_xi =
      Core::Geo::reference_to_volume_element_coordinates<distype_target>(*target_ele, globgp);
  if (!target_xi and found != ((int)foundeles.size() - 1)) return false;

  // save distance of gp
  if (target_xi and target_xi->norm2() < gpdist)
  {
    gpdist = target_xi->norm2();
    gpid = foundeles[found];
    AuxXi.clear();
    for (int d = 0; d < dim_target; ++d) AuxXi(d) = (*target_xi)(d);
  }

  // Check parameter space mapping
  const bool proj =
      target_xi and
      Core::Geo::parameter_space_violation(Axi, distype_source) <= parameter_space_tolerance and
      Core::Geo::parameter_space_violation(*target_xi, distype_target) <= parameter_space_tolerance;

  // if gp outside continue or eval nearest gp
  if (!proj and found != ((int)foundeles.size() - 1)) return false;
  Core::LinAlg::Matrix<dim_target, 1> Bxi;
  if (proj)
    Bxi = *target_xi;
  else
  {
    // Gauss point outside of the other discretization: skip, as without candidates
    if (gpid < 0) return true;

    for (int d = 0; d < dim_target; ++d) Bxi(d) = AuxXi(d);
    target_ele = Bdis.g_element(gpid);
  }

  // for "target" side
  Utils::shape_function<distype_source>(source_val_A, Axi.data(), dq);
  Utils::shape_function<distype_target>(target_val_A, Bxi.data());

  // evaluate Lagrange multiplier shape functions (on source element)
  Utils::dual_shape_function<distype_source>(lmval_A, Axi.data(), source_ele, dq);

  // compute cell D/M matrix ****************************************
  // dual shape functions
  for (int j = 0; j < nsource_; ++j)
  {
    Core::Nodes::Node* cnode = source_ele.nodes()[j];
    if (cnode->owner() != Core::Communication::my_mpi_rank(Adis.get_comm())) continue;

    const int nsource_dof = Adis.num_dof(dofseta, cnode);

    if (shape == shape_std)
    {
      for (int j = 0; j < nsource_; ++j)
      {
        Core::Nodes::Node* cnode = source_ele.nodes()[j];
        int nsource_dof = Adis.num_dof(dofseta, cnode);

        // loop over source dofs
        for (int jdof = 0; jdof < nsource_dof; ++jdof)
        {
          int row = Adis.dof(dofseta, cnode, jdof);

          // integrate M
          for (int k = 0; k < ntarget_; ++k)
          {
            Core::Nodes::Node* target_node = target_ele->nodes()[k];
            int ntarget_dof = Bdis.num_dof(dofsetb, target_node);

            for (int kdof = 0; kdof < ntarget_dof; ++kdof)
            {
              int col = Bdis.dof(dofsetb, target_node, kdof);

              // multiply the two shape functions
              double prod = source_val_A(j) * target_val_A(k) * jac * wgt;

              // dof to dof
              if (jdof == kdof)
              {
                if (abs(prod) > VOLMORTARINTTOL) M.assemble(prod, row, col);
              }
            }
          }

          // integrate D
          for (int k = 0; k < nsource_; ++k)
          {
            Core::Nodes::Node* source_node = source_ele.nodes()[k];
            int nddof = Adis.num_dof(dofseta, source_node);

            for (int kdof = 0; kdof < nddof; ++kdof)
            {
              // multiply the two shape functions
              double prod = source_val_A(j) * source_val_A(k) * jac * wgt;

              // dof to dof
              if (jdof == kdof)
              {
                if (abs(prod) > VOLMORTARINTTOL) D.assemble(prod, row, row);
              }
            }
          }
        }
      }
    }
    else if (shape == shape_dual)
    {
      // loop over source dofs
      for (int jdof = 0; jdof < nsource_dof; ++jdof)
      {
        const int row = Adis.dof(dofseta, cnode, jdof);

        if (not PAB_dofrowmap.my_gid(row)) continue;

        // integrate D
        const double prod2 = lmval_A(j) * source_val_A(j) * jac * wgt;
        if (abs(prod2) > VOLMORTARINTTOL) D.assemble(prod2, row, row);

        // integrate M
        for (int k = 0; k < ntarget_; ++k)
        {
          Core::Nodes::Node* target_node = target_ele->nodes()[k];
          const int col = Bdis.dof(dofsetb, target_node, jdof);

          if (not PAB_dofcolmap.my_gid(col)) continue;

          // multiply the two shape functions
          const double prod = lmval_A(j) * target_val_A(k) * jac * wgt;

          if (abs(prod) > VOLMORTARINTTOL) M.assemble(prod, row, col);
        }
      }
    }
    else
    {
      FOUR_C_THROW("ERROR: Unknown shape!");
    }
  }

  return true;
}


/*----------------------------------------------------------------------*
 |  ctor (public)                                            farah 01/14|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
Coupling::VolMortar::VolMortarIntegrator<distype_source, distype_target>::VolMortarIntegrator(
    Teuchos::ParameterList& params)
{
  // get type of quadratic modification
  dualquad_ = Teuchos::getIntegralValue<DualQuad>(params, "DUALQUAD");

  // get type of quadratic modification
  shape_ = Teuchos::getIntegralValue<Shapefcn>(params, "SHAPEFCN");

  // define gp rule
  initialize_gp();
}


/*----------------------------------------------------------------------*
 |  Initialize gauss points                                  farah 01/14|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
void Coupling::VolMortar::VolMortarIntegrator<distype_source, distype_target>::initialize_gp(
    bool integrateele, int domain, Core::FE::CellType shape)
{
  // init shape of integration domain
  Core::FE::CellType intshape = Core::FE::CellType::dis_none;

  if (integrateele)
  {
    if (domain == 0)
      intshape = distype_source;
    else if (domain == 1)
      intshape = distype_target;
    else
      FOUR_C_THROW("integration domain not specified!");
  }
  else
  {
    if (ndim_ == 2)
      intshape = Core::FE::CellType::tri3;
    else if (ndim_ == 3)
      intshape = shape;
    else
      FOUR_C_THROW("wrong dimension!");
  }

  //*******************************
  // choose Gauss rule accordingly
  //*******************************
  switch (intshape)
  {
    case Core::FE::CellType::tri3:
    {
      Core::FE::GaussRule2D mygaussrule = Core::FE::GaussRule2D::tri_7point;

      const Core::FE::IntegrationPoints2D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 2);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::tet4:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::tet_45point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::tet10:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::tet_45point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::hex8:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::hex_27point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::hex20:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::hex_125point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::hex27:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::hex_125point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    case Core::FE::CellType::pyramid5:
    {
      Core::FE::GaussRule3D mygaussrule = Core::FE::GaussRule3D::pyramid_8point;

      const Core::FE::IntegrationPoints3D intpoints(mygaussrule);
      ngp_ = intpoints.nquad;
      coords_.reshape(ngp_, 3);
      weights_.resize(ngp_);
      for (int i = 0; i < ngp_; ++i)
      {
        coords_(i, 0) = intpoints.qxg[i][0];
        coords_(i, 1) = intpoints.qxg[i][1];
        coords_(i, 2) = intpoints.qxg[i][2];
        weights_[i] = intpoints.qwgt[i];
      }
      break;
    }
    default:
    {
      FOUR_C_THROW("ERROR: VolMortarIntegrator: This element type is not implemented!");
      break;
    }
  }  // switch(eletype)

  return;
}


/*----------------------------------------------------------------------*
 |  Compute D/M entries for Volumetric Mortar                farah 01/14|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
void Coupling::VolMortar::VolMortarIntegrator<distype_source, distype_target>::integrate_cells_2d(
    Core::Elements::Element& source_ele, Core::Elements::Element& target_ele, Mortar::IntCell& cell,
    Core::LinAlg::SparseMatrix& dmatrix, Core::LinAlg::SparseMatrix& mmatrix,
    const Core::FE::Discretization& source_dis, const Core::FE::Discretization& target_dis,
    int source_dofset, int target_dofset)
{
  // create empty vectors for shape fct. evaluation
  Core::LinAlg::Matrix<nsource_, 1> source_val;
  Core::LinAlg::Matrix<ntarget_, 1> target_val;
  Core::LinAlg::Matrix<nsource_, 1> lmval;

  //**********************************************************************
  // loop over all Gauss points for integration
  //**********************************************************************
  for (int gp = 0; gp < ngp_; ++gp)
  {
    //    // coordinates and weight
    Core::LinAlg::Matrix<2, 1> eta;
    for (int d = 0; d < 2; ++d) eta(d) = coords_(gp, d);
    double wgt = weights_[gp];

    // get global Gauss point coordinates
    Core::LinAlg::Matrix<3, 1> globgp(Core::LinAlg::Initialization::zero);
    cell.local_to_global(eta.data(), globgp.data(), 0);

    // map gp into source and target para space
    const auto source_xi =
        Core::Geo::reference_to_volume_element_coordinates<distype_source>(source_ele, globgp);
    const auto target_xi =
        Core::Geo::reference_to_volume_element_coordinates<distype_target>(target_ele, globgp);
    FOUR_C_ASSERT_ALWAYS(
        source_xi and target_xi, "Evaluation of element coordinates not converged!");

    // Check parameter space mapping
    if (Core::Geo::parameter_space_violation(*source_xi, distype_source) > 1.0e-10 or
        Core::Geo::parameter_space_violation(*target_xi, distype_target) > 1.0e-10)
      FOUR_C_THROW(
          "Gauss point outside of source element {} (xi = {}, {}) or target element {} (xi = {}, "
          "{}).",
          source_ele.id(), (*source_xi)(0), (*source_xi)(1), target_ele.id(), (*target_xi)(0),
          (*target_xi)(1));

    // evaluate trace space shape functions (on both elements)
    Utils::shape_function<distype_source>(source_val, source_xi->data());
    Utils::shape_function<distype_target>(target_val, target_xi->data());

    // evaluate Lagrange multiplier shape functions (on source element)
    Utils::dual_shape_function<distype_source>(lmval, source_xi->data(), source_ele);

    // evaluate the integration cell Jacobian
    double jac = cell.jacobian();

    // compute segment D/M matrix ****************************************
    // standard shape functions
    if (shape_ == shape_std)
    {
      for (int j = 0; j < nsource_; ++j)
      {
        Core::Nodes::Node* cnode = source_ele.nodes()[j];
        int nsource_dof = source_dis.num_dof(source_dofset, cnode);

        if (cnode->owner() != Core::Communication::my_mpi_rank(source_dis.get_comm())) continue;

        // loop over source dofs
        for (int jdof = 0; jdof < nsource_dof; ++jdof)
        {
          int row = source_dis.dof(source_dofset, cnode, jdof);

          ////////////////////////////////////////
          // integrate M
          for (int k = 0; k < ntarget_; ++k)
          {
            Core::Nodes::Node* target_node = target_ele.nodes()[k];
            int ntarget_dof = target_dis.num_dof(target_dofset, target_node);

            for (int kdof = 0; kdof < ntarget_dof; ++kdof)
            {
              int col = target_dis.dof(target_dofset, target_node, kdof);

              // multiply the two shape functions
              double prod = source_val(j) * target_val(k) * jac * wgt;

              // dof to dof
              if (jdof == kdof)
              {
                if (abs(prod) > VOLMORTARINTTOL) mmatrix.assemble(prod, row, col);
              }
            }
          }

          ////////////////////////////////////////
          // integrate D
          for (int k = 0; k < nsource_; ++k)
          {
            Core::Nodes::Node* source_node = source_ele.nodes()[k];
            int nddof = source_dis.num_dof(source_dofset, source_node);

            for (int kdof = 0; kdof < nddof; ++kdof)
            {
              // int col = source_dis->Dof(source_dofset,source_node,kdof);

              // multiply the two shape functions
              double prod = source_val(j) * source_val(k) * jac * wgt;

              // dof to dof
              if (jdof == kdof)
              {
                if (abs(prod) > VOLMORTARINTTOL) dmatrix.assemble(prod, row, row);
              }
            }
          }
        }
      }
    }
    else if (shape_ == shape_dual)
    {
      for (int j = 0; j < nsource_; ++j)
      {
        Core::Nodes::Node* cnode = source_ele.nodes()[j];

        if (cnode->owner() != Core::Communication::my_mpi_rank(source_dis.get_comm())) continue;

        int nsource_dof = source_dis.num_dof(source_dofset, cnode);

        // loop over source dofs
        for (int jdof = 0; jdof < nsource_dof; ++jdof)
        {
          int row = source_dis.dof(source_dofset, cnode, jdof);

          ////////////////////////////////////////////////////////////////
          // integrate M and D
          for (int k = 0; k < ntarget_; ++k)
          {
            Core::Nodes::Node* target_node = target_ele.nodes()[k];
            int ntarget_dof = target_dis.num_dof(target_dofset, target_node);

            for (int kdof = 0; kdof < ntarget_dof; ++kdof)
            {
              int col = target_dis.dof(target_dofset, target_node, kdof);

              // multiply the two shape functions
              double prod = lmval(j) * target_val(k) * jac * wgt;

              // dof to dof
              if (jdof == kdof)
              {
                if (abs(prod) > VOLMORTARINTTOL) mmatrix.assemble(prod, row, col);
                if (abs(prod) > VOLMORTARINTTOL) dmatrix.assemble(prod, row, row);
              }
            }
          }
          ////////////////////////////////////////////////////////////////
        }
      }
    }
    else
    {
      FOUR_C_THROW("ERROR: Unknown shape function!");
    }
  }  // end gp loop
}


/*----------------------------------------------------------------------*
 |  Compute D/M entries for Volumetric Mortar                farah 01/14|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
void Coupling::VolMortar::VolMortarIntegrator<distype_source, distype_target>::integrate_cells_3d(
    Core::Elements::Element& Aele, Core::Elements::Element& Bele, Coupling::VolMortar::Cell& cell,
    Core::LinAlg::SparseMatrix& dmatrix_A, Core::LinAlg::SparseMatrix& mmatrix_A,
    Core::LinAlg::SparseMatrix& dmatrix_B, Core::LinAlg::SparseMatrix& mmatrix_B,
    const Core::FE::Discretization& Adis, const Core::FE::Discretization& Bdis, int source_dofset_A,
    int target_dofset_A, int source_dofset_B, int target_dofset_B)
{
  if (shape_ == shape_std) FOUR_C_THROW("ERROR: std. shape functions not supported");

  // create empty vectors for shape fct. evaluation
  Core::LinAlg::Matrix<nsource_, 1> source_val_A;
  Core::LinAlg::Matrix<ntarget_, 1> target_val_A;
  Core::LinAlg::Matrix<nsource_, 1> lmval_A;
  Core::LinAlg::Matrix<ntarget_, 1> lmval_B;

  //**********************************************************************
  // loop over all Gauss points for integration
  //**********************************************************************
  for (int gp = 0; gp < ngp_; ++gp)
  {
    // coordinates and weight
    Core::LinAlg::Matrix<3, 1> eta;
    for (int d = 0; d < 3; ++d) eta(d) = coords_(gp, d);
    double wgt = weights_[gp];

    // get global Gauss point coordinates
    Core::LinAlg::Matrix<3, 1> globgp(Core::LinAlg::Initialization::zero);
    cell.local_to_global(eta.data(), globgp.data());

    // map gp into A and B para space
    const auto Axi =
        Core::Geo::reference_to_volume_element_coordinates<distype_source>(Aele, globgp);
    const auto Bxi =
        Core::Geo::reference_to_volume_element_coordinates<distype_target>(Bele, globgp);
    FOUR_C_ASSERT_ALWAYS(Axi and Bxi, "Evaluation of element coordinates not converged!");

    // evaluate the integration cell Jacobian
    double jac = 0.0;
    if (cell.shape() == Core::FE::CellType::tet4)
      jac = cell.vol();
    else if (cell.shape() == Core::FE::CellType::hex8)
      jac = cell.calc_jac(eta.data());
    else
      FOUR_C_THROW("used shape not supported in volmortar integrator!");

    // Check parameter space mapping
    if (Core::Geo::parameter_space_violation(*Axi, distype_source) > parameter_space_tolerance or
        Core::Geo::parameter_space_violation(*Bxi, distype_target) > parameter_space_tolerance)
      continue;

    // evaluate trace space shape functions (on both elements)
    Utils::shape_function<distype_source>(source_val_A, Axi->data());
    Utils::shape_function<distype_target>(target_val_A, Bxi->data());

    // evaluate Lagrange multiplier shape functions (on source element)
    Utils::dual_shape_function<distype_source>(lmval_A, Axi->data(), Aele, dualquad_);
    Utils::dual_shape_function<distype_target>(lmval_B, Bxi->data(), Bele, dualquad_);

    // compute cell D/M matrix ****************************************
    // dual shape functions
    for (int j = 0; j < nsource_; ++j)
    {
      Core::Nodes::Node* cnode = Aele.nodes()[j];
      int nsource_dof = Adis.num_dof(source_dofset_A, cnode);

      // loop over source dofs
      for (int jdof = 0; jdof < nsource_dof; ++jdof)
      {
        int row = Adis.dof(source_dofset_A, cnode, jdof);

        // integrate M and D
        for (int k = 0; k < ntarget_; ++k)
        {
          Core::Nodes::Node* target_node = Bele.nodes()[k];
          int ntarget_dof = Bdis.num_dof(target_dofset_A, target_node);

          for (int kdof = 0; kdof < ntarget_dof; ++kdof)
          {
            int col = Bdis.dof(target_dofset_A, target_node, kdof);

            // multiply the two shape functions
            double prod = lmval_A(j) * target_val_A(k) * jac * wgt;

            // dof to dof
            if (jdof == kdof)
            {
              if (abs(prod) > VOLMORTARINTTOL) mmatrix_A.assemble(prod, row, col);
              if (abs(prod) > VOLMORTARINTTOL) dmatrix_A.assemble(prod, row, row);
            }
          }
        }
      }
    }

    // compute cell D/M matrix ****************************************
    // dual shape functions
    for (int j = 0; j < ntarget_; ++j)
    {
      Core::Nodes::Node* cnode = Bele.nodes()[j];
      int nsource_dof = Bdis.num_dof(source_dofset_B, cnode);

      // loop over source dofs
      for (int jdof = 0; jdof < nsource_dof; ++jdof)
      {
        int row = Bdis.dof(source_dofset_B, cnode, jdof);

        // integrate M and D
        for (int k = 0; k < nsource_; ++k)
        {
          Core::Nodes::Node* target_node = Aele.nodes()[k];
          int ntarget_dof = Adis.num_dof(target_dofset_B, target_node);

          for (int kdof = 0; kdof < ntarget_dof; ++kdof)
          {
            int col = Adis.dof(target_dofset_B, target_node, kdof);

            // multiply the two shape functions
            double prod = lmval_B(j) * source_val_A(k) * jac * wgt;

            // dof to dof
            if (jdof == kdof)
            {
              if (abs(prod) > VOLMORTARINTTOL) mmatrix_B.assemble(prod, row, col);
              if (abs(prod) > VOLMORTARINTTOL) dmatrix_B.assemble(prod, row, row);
            }
          }
        }
      }
    }
  }  // end gp loop

  return;
}


/*----------------------------------------------------------------------*
 |  Compute D/M entries for Volumetric Mortar                farah 04/14|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
void Coupling::VolMortar::VolMortarIntegrator<distype_source,
    distype_target>::integrate_cells_3d_direct_diveregence(Core::Elements::Element& Aele,
    Core::Elements::Element& Bele, Cut::VolumeCell& vc,
    std::shared_ptr<Core::FE::GaussPoints> intpoints, bool switched_conf,
    Core::LinAlg::SparseMatrix& dmatrix_A, Core::LinAlg::SparseMatrix& mmatrix_A,
    Core::LinAlg::SparseMatrix& dmatrix_B, Core::LinAlg::SparseMatrix& mmatrix_B,
    const Core::FE::Discretization& Adis, const Core::FE::Discretization& Bdis, int source_dofset_A,
    int target_dofset_A, int source_dofset_B, int target_dofset_B)
{
  if (shape_ == shape_std) FOUR_C_THROW("ERROR: std. shape functions not supported");

  // create empty vectors for shape fct. evaluation
  Core::LinAlg::Matrix<nsource_, 1> source_val_A;
  Core::LinAlg::Matrix<ntarget_, 1> target_val_A;
  Core::LinAlg::Matrix<nsource_, 1> lmval_A;
  Core::LinAlg::Matrix<ntarget_, 1> lmval_B;

  //**********************************************************************
  // loop over all Gauss points for integration
  //**********************************************************************
  for (int gp = 0; gp < intpoints->num_points(); ++gp)
  {
    double weight_out = intpoints->weight(gp);
    // coordinates and weight
    Core::LinAlg::Matrix<3, 1> eta(intpoints->point(gp));

    Core::LinAlg::Matrix<3, 1> globgp(Core::LinAlg::Initialization::zero);

    if (switched_conf)
      globgp = Core::Geo::element_to_reference_coordinates<distype_source>(Aele, eta);
    else
      globgp = Core::Geo::element_to_reference_coordinates<distype_target>(Bele, eta);

    // map gp into A and B para space
    const auto Axi =
        Core::Geo::reference_to_volume_element_coordinates<distype_source>(Aele, globgp);
    const auto Bxi =
        Core::Geo::reference_to_volume_element_coordinates<distype_target>(Bele, globgp);
    FOUR_C_ASSERT_ALWAYS(Axi and Bxi, "Evaluation of element coordinates not converged!");

    // evaluate the integration cell Jacobian
    double jac = 0.0;

    if (switched_conf)
      jac = Utils::jacobian<distype_source>(Axi->data(), Aele);
    else
      jac = Utils::jacobian<distype_target>(Bxi->data(), Bele);

    // evaluate trace space shape functions (on both elements)
    Utils::shape_function<distype_source>(source_val_A, Axi->data());
    Utils::shape_function<distype_target>(target_val_A, Bxi->data());

    // evaluate Lagrange multiplier shape functions (on source element)
    Utils::dual_shape_function<distype_source>(lmval_A, Axi->data(), Aele, dualquad_);
    Utils::dual_shape_function<distype_target>(lmval_B, Bxi->data(), Bele, dualquad_);

    // compute cell D/M matrix ****************************************
    // dual shape functions
    for (int j = 0; j < nsource_; ++j)
    {
      Core::Nodes::Node* cnode = Aele.nodes()[j];
      int nsource_dof = Adis.num_dof(source_dofset_A, cnode);

      // loop over source dofs
      for (int jdof = 0; jdof < nsource_dof; ++jdof)
      {
        int row = Adis.dof(source_dofset_A, cnode, jdof);

        // integrate M and D
        for (int k = 0; k < ntarget_; ++k)
        {
          Core::Nodes::Node* target_node = Bele.nodes()[k];
          int ntarget_dof = Bdis.num_dof(target_dofset_A, target_node);

          for (int kdof = 0; kdof < ntarget_dof; ++kdof)
          {
            int col = Bdis.dof(target_dofset_A, target_node, kdof);

            // multiply the two shape functions
            double prod = lmval_A(j) * target_val_A(k) * jac * weight_out;
            //              std::cout << "PROD1 = " << prod  << " row= " << row << "  col= " << col
            //              << "  j= " << j<<  "  nsource_dof= " << nsource_dof<< std::endl;
            //              cnode->print(cout);
            // dof to dof
            if (jdof == kdof)
            {
              if (abs(prod) > VOLMORTARINTTOL) mmatrix_A.assemble(prod, row, col);
              if (abs(prod) > VOLMORTARINTTOL) dmatrix_A.assemble(prod, row, row);
            }
          }
        }
      }
    }

    // compute cell D/M matrix ****************************************
    // dual shape functions
    for (int j = 0; j < ntarget_; ++j)
    {
      Core::Nodes::Node* cnode = Bele.nodes()[j];
      int nsource_dof = Bdis.num_dof(source_dofset_B, cnode);

      // loop over source dofs
      for (int jdof = 0; jdof < nsource_dof; ++jdof)
      {
        int row = Bdis.dof(source_dofset_B, cnode, jdof);

        // integrate M and D
        for (int k = 0; k < nsource_; ++k)
        {
          Core::Nodes::Node* target_node = Aele.nodes()[k];
          int ntarget_dof = Adis.num_dof(target_dofset_B, target_node);

          for (int kdof = 0; kdof < ntarget_dof; ++kdof)
          {
            int col = Adis.dof(target_dofset_B, target_node, kdof);

            // multiply the two shape functions
            double prod = lmval_B(j) * source_val_A(k) * jac * weight_out;
            //              std::cout << "PROD2 = " << prod  << " row= " << row << "  col= " <<
            //              col<< std::endl; cnode->print(cout);

            // dof to dof
            if (jdof == kdof)
            {
              if (abs(prod) > VOLMORTARINTTOL) mmatrix_B.assemble(prod, row, col);
              if (abs(prod) > VOLMORTARINTTOL) dmatrix_B.assemble(prod, row, row);
            }
          }
        }
      }
    }
  }  // end gp loop
}


/*----------------------------------------------------------------------*
 |  Compute D/M entries for Volumetric Mortar                farah 04/14|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
void Coupling::VolMortar::VolMortarIntegrator<distype_source,
    distype_target>::integrate_ele_based_3d_a_dis(Core::Elements::Element& Aele,
    std::vector<int>& foundeles, Core::LinAlg::SparseMatrix& dmatrix_A,
    Core::LinAlg::SparseMatrix& mmatrix_A, const Core::FE::Discretization& Adis,
    const Core::FE::Discretization& Bdis, int dofsetA, int dofsetB)
{
  if (shape_ == shape_std) FOUR_C_THROW("ERROR: std. shape functions not supported");

  // create empty vectors for shape fct. evaluation
  Core::LinAlg::Matrix<nsource_, 1> source_val_A;
  Core::LinAlg::Matrix<ntarget_, 1> target_val_A;
  Core::LinAlg::Matrix<nsource_, 1> lmval_A;

  //**********************************************************************
  // loop over all Gauss points for integration
  //**********************************************************************
  for (int gp = 0; gp < ngp_; ++gp)
  {
    // coordinates and weight
    Core::LinAlg::Matrix<3, 1> eta;
    for (int d = 0; d < 3; ++d) eta(d) = coords_(gp, d);
    double wgt = weights_[gp];
    double jac = 0.0;
    Core::LinAlg::Matrix<3, 1> globgp(Core::LinAlg::Initialization::zero);

    // quantities for eval. outside gp
    double gpdist = 1.0e12;
    int gpid = -1;  // no converged candidate yet
    Core::LinAlg::Matrix<Core::FE::dim<distype_target>, 1> AuxXi(
        Core::LinAlg::Initialization::zero);

    // evaluate the integration cell Jacobian
    jac = Utils::jacobian<distype_source>(eta.data(), Aele);

    // get global Gauss point coordinates
    globgp = Core::Geo::element_to_reference_coordinates<distype_source>(Aele, eta);

    // map gp into A and B para space
    const auto Axi =
        Core::Geo::reference_to_volume_element_coordinates<distype_source>(Aele, globgp);
    FOUR_C_ASSERT_ALWAYS(Axi, "Evaluation of element coordinates not converged!");

    // loop over beles
    for (int found = 0; found < (int)foundeles.size(); ++found)
    {
      // get target element
      Core::Elements::Element* Bele = Bdis.g_element(foundeles[found]);
      const auto local =
          Core::Geo::reference_to_volume_element_coordinates<distype_target>(*Bele, globgp);
      if (!local and found != ((int)foundeles.size() - 1)) continue;

      // save distance of gp
      if (local and local->norm2() < gpdist)
      {
        gpdist = local->norm2();
        gpid = foundeles[found];
        AuxXi = *local;
      }

      // Check parameter space mapping
      const bool proj =
          local and
          Core::Geo::parameter_space_violation(*Axi, distype_source) <=
              parameter_space_tolerance and
          Core::Geo::parameter_space_violation(*local, distype_target) <= parameter_space_tolerance;

      // if gp outside continue or eval nearest gp
      if (!proj and found != ((int)foundeles.size() - 1)) continue;
      // Gauss point outside of the other discretization: skip, as without candidates
      if (!proj and gpid < 0) continue;
      const Core::LinAlg::Matrix<Core::FE::dim<distype_target>, 1> Bxi = proj ? *local : AuxXi;
      if (!proj) Bele = Bdis.g_element(gpid);

      // for "target" side
      Utils::shape_function<distype_source>(source_val_A, Axi->data(), dualquad_);
      Utils::shape_function<distype_target>(target_val_A, Bxi.data());

      // evaluate Lagrange multiplier shape functions (on source element)
      Utils::dual_shape_function<distype_source>(lmval_A, Axi->data(), Aele, dualquad_);

      // compute cell D/M matrix ****************************************
      // dual shape functions
      for (int j = 0; j < nsource_; ++j)
      {
        Core::Nodes::Node* cnode = Aele.nodes()[j];
        if (cnode->owner() != Core::Communication::my_mpi_rank(Adis.get_comm())) continue;

        int nsource_dof = Adis.num_dof(dofsetA, cnode);

        // loop over source dofs
        for (int jdof = 0; jdof < nsource_dof; ++jdof)
        {
          int row = Adis.dof(dofsetA, cnode, jdof);

          // integrate D
          double prod2 = lmval_A(j) * source_val_A(j) * jac * wgt;
          if (abs(prod2) > VOLMORTARINTTOL) dmatrix_A.assemble(prod2, row, row);

          // integrate M
          for (int k = 0; k < ntarget_; ++k)
          {
            Core::Nodes::Node* target_node = Bele->nodes()[k];
            int col = Bdis.dof(dofsetB, target_node, jdof);

            // multiply the two shape functions
            double prod = lmval_A(j) * target_val_A(k) * jac * wgt;

            if (abs(prod) > VOLMORTARINTTOL) mmatrix_A.assemble(prod, row, col);
          }
        }
      }

      break;
    }  // beles
  }  // end gp loop
}


/*----------------------------------------------------------------------*
 |  Compute D/M entries for Volumetric Mortar                farah 04/14|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
void Coupling::VolMortar::VolMortarIntegrator<distype_source,
    distype_target>::integrate_ele_based_3d_b_dis(Core::Elements::Element& Bele,
    std::vector<int>& foundeles, Core::LinAlg::SparseMatrix& dmatrix_B,
    Core::LinAlg::SparseMatrix& mmatrix_B, const Core::FE::Discretization& Adis,
    const Core::FE::Discretization& Bdis, int dofsetA, int dofsetB)
{
  if (shape_ == shape_std) FOUR_C_THROW("ERROR: std. shape functions not supported");

  // create empty vectors for shape fct. evaluation
  Core::LinAlg::Matrix<nsource_, 1> target_val_A;
  Core::LinAlg::Matrix<ntarget_, 1> source_val_B;
  Core::LinAlg::Matrix<ntarget_, 1> lmval_B;

  //**********************************************************************
  // loop over all Gauss points for integration
  //**********************************************************************
  for (int gp = 0; gp < ngp_; ++gp)
  {
    //    // coordinates and weight
    Core::LinAlg::Matrix<3, 1> eta;
    for (int d = 0; d < 3; ++d) eta(d) = coords_(gp, d);
    double wgt = weights_[gp];
    double jac = 0.0;
    Core::LinAlg::Matrix<3, 1> globgp(Core::LinAlg::Initialization::zero);

    // quantities for eval. outside gp
    double gpdist = 1.0e12;
    int gpid = -1;  // no converged candidate yet
    Core::LinAlg::Matrix<Core::FE::dim<distype_source>, 1> AuxXi(
        Core::LinAlg::Initialization::zero);

    // evaluate the integration cell Jacobian
    jac = Utils::jacobian<distype_target>(eta.data(), Bele);

    // get global Gauss point coordinates
    globgp = Core::Geo::element_to_reference_coordinates<distype_target>(Bele, eta);

    // map gp into A and B para space
    const auto Bxi =
        Core::Geo::reference_to_volume_element_coordinates<distype_target>(Bele, globgp);
    FOUR_C_ASSERT_ALWAYS(Bxi, "Evaluation of element coordinates not converged!");

    // loop over beles
    for (int found = 0; found < (int)foundeles.size(); ++found)
    {
      // get target element
      Core::Elements::Element* Aele = Adis.g_element(foundeles[found]);
      const auto local =
          Core::Geo::reference_to_volume_element_coordinates<distype_source>(*Aele, globgp);
      if (!local and found != ((int)foundeles.size() - 1)) continue;

      // save distance of gp
      if (local and local->norm2() < gpdist)
      {
        gpdist = local->norm2();
        gpid = foundeles[found];
        AuxXi = *local;
      }

      // Check parameter space mapping
      const bool proj =
          local and
          Core::Geo::parameter_space_violation(*local, distype_source) <=
              parameter_space_tolerance and
          Core::Geo::parameter_space_violation(*Bxi, distype_target) <= parameter_space_tolerance;

      // if gp outside continue or eval nearest gp
      if (!proj and found != ((int)foundeles.size() - 1)) continue;
      // Gauss point outside of the other discretization: skip, as without candidates
      if (!proj and gpid < 0) continue;
      const Core::LinAlg::Matrix<Core::FE::dim<distype_source>, 1> Axi = proj ? *local : AuxXi;
      if (!proj) Aele = Adis.g_element(gpid);

      // evaluate trace space shape functions (on both elements)
      Utils::shape_function<distype_target>(source_val_B, Bxi->data(), dualquad_);
      Utils::shape_function<distype_source>(target_val_A, Axi.data());

      // evaluate Lagrange multiplier shape functions (on source element)
      Utils::dual_shape_function<distype_target>(lmval_B, Bxi->data(), Bele, dualquad_);
      // compute cell D/M matrix ****************************************
      // dual shape functions
      for (int j = 0; j < ntarget_; ++j)
      {
        Core::Nodes::Node* cnode = Bele.nodes()[j];
        if (cnode->owner() != Core::Communication::my_mpi_rank(Bdis.get_comm())) continue;

        int nsource_dof = Bdis.num_dof(dofsetB, cnode);

        // loop over source dofs
        for (int jdof = 0; jdof < nsource_dof; ++jdof)
        {
          int row = Bdis.dof(dofsetB, cnode, jdof);

          // integrate D
          double prod2 = lmval_B(j) * source_val_B(j) * jac * wgt;
          if (abs(prod2) > VOLMORTARINTTOL) dmatrix_B.assemble(prod2, row, row);

          // integrate M
          for (int k = 0; k < nsource_; ++k)
          {
            Core::Nodes::Node* target_node = Aele->nodes()[k];
            int col = Adis.dof(dofsetA, target_node, jdof);

            // multiply the two shape functions
            double prod = lmval_B(j) * target_val_A(k) * jac * wgt;

            if (abs(prod) > VOLMORTARINTTOL) mmatrix_B.assemble(prod, row, col);
          }
        }
      }

      break;
    }  // beles
  }  // end gp loop
}


/*----------------------------------------------------------------------*
 |  Compute D/M entries for Volumetric Mortar                farah 01/14|
 |  This function is for element-wise integration when an               |
 |  element is completely located within an other element               |
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
void Coupling::VolMortar::VolMortarIntegrator<distype_source, distype_target>::integrate_ele_3d(
    int domain, Core::Elements::Element& Aele, Core::Elements::Element& Bele,
    Core::LinAlg::SparseMatrix& dmatrix_A, Core::LinAlg::SparseMatrix& mmatrix_A,
    Core::LinAlg::SparseMatrix& dmatrix_B, Core::LinAlg::SparseMatrix& mmatrix_B,
    const Core::FE::Discretization& Adis, const Core::FE::Discretization& Bdis, int source_dofset_A,
    int target_dofset_A, int source_dofset_B, int target_dofset_B)
{
  if (shape_ == shape_std) FOUR_C_THROW("ERROR: std. shape functions not supported");

  // create empty vectors for shape fct. evaluation
  Core::LinAlg::Matrix<nsource_, 1> source_val_A;
  Core::LinAlg::Matrix<ntarget_, 1> target_val_A;
  Core::LinAlg::Matrix<nsource_, 1> lmval_A;
  Core::LinAlg::Matrix<ntarget_, 1> lmval_B;

  //**********************************************************************
  // loop over all Gauss points for integration
  //**********************************************************************
  for (int gp = 0; gp < ngp_; ++gp)
  {
    //    // coordinates and weight
    Core::LinAlg::Matrix<3, 1> eta;
    for (int d = 0; d < 3; ++d) eta(d) = coords_(gp, d);
    double wgt = weights_[gp];
    double jac = 0.0;
    Core::LinAlg::Matrix<3, 1> globgp(Core::LinAlg::Initialization::zero);


    if (domain == 0)
    {
      // evaluate the integration cell Jacobian
      jac = Utils::jacobian<distype_source>(eta.data(), Aele);

      // get global Gauss point coordinates
      globgp = Core::Geo::element_to_reference_coordinates<distype_source>(Aele, eta);
    }
    else if (domain == 1)
    {
      // evaluate the integration cell Jacobian
      jac = Utils::jacobian<distype_target>(eta.data(), Bele);

      // get global Gauss point coordinates
      globgp = Core::Geo::element_to_reference_coordinates<distype_target>(Bele, eta);
    }
    else
      FOUR_C_THROW("wrong domain for integration!");


    // map gp into A and B para space
    const auto Axi =
        Core::Geo::reference_to_volume_element_coordinates<distype_source>(Aele, globgp);
    const auto Bxi =
        Core::Geo::reference_to_volume_element_coordinates<distype_target>(Bele, globgp);
    FOUR_C_ASSERT_ALWAYS(Axi and Bxi, "Evaluation of element coordinates not converged!");

    // evaluate trace space shape functions (on both elements)
    Utils::shape_function<distype_source>(source_val_A, Axi->data());
    Utils::shape_function<distype_target>(target_val_A, Bxi->data());

    // evaluate Lagrange multiplier shape functions (on source element)
    Utils::dual_shape_function<distype_source>(lmval_A, Axi->data(), Aele, dualquad_);
    Utils::dual_shape_function<distype_target>(lmval_B, Bxi->data(), Bele, dualquad_);

    // compute cell D/M matrix ****************************************
    // dual shape functions
    for (int j = 0; j < nsource_; ++j)
    {
      Core::Nodes::Node* cnode = Aele.nodes()[j];
      int nsource_dof = Adis.num_dof(source_dofset_A, cnode);

      // loop over source dofs
      for (int jdof = 0; jdof < nsource_dof; ++jdof)
      {
        int row = Adis.dof(source_dofset_A, cnode, jdof);

        // integrate M and D
        for (int k = 0; k < ntarget_; ++k)
        {
          Core::Nodes::Node* target_node = Bele.nodes()[k];
          int ntarget_dof = Bdis.num_dof(target_dofset_A, target_node);

          for (int kdof = 0; kdof < ntarget_dof; ++kdof)
          {
            int col = Bdis.dof(target_dofset_A, target_node, kdof);

            // multiply the two shape functions
            double prod = lmval_A(j) * target_val_A(k) * jac * wgt;

            // dof to dof
            if (jdof == kdof)
            {
              if (abs(prod) > VOLMORTARINTTOL) mmatrix_A.assemble(prod, row, col);
              if (abs(prod) > VOLMORTARINTTOL) dmatrix_A.assemble(prod, row, row);
            }
          }
        }
      }
    }

    // compute cell D/M matrix ****************************************
    // dual shape functions
    for (int j = 0; j < ntarget_; ++j)
    {
      Core::Nodes::Node* cnode = Bele.nodes()[j];
      int nsource_dof = Bdis.num_dof(source_dofset_B, cnode);

      // loop over source dofs
      for (int jdof = 0; jdof < nsource_dof; ++jdof)
      {
        int row = Bdis.dof(source_dofset_B, cnode, jdof);

        // integrate M and D
        for (int k = 0; k < nsource_; ++k)
        {
          Core::Nodes::Node* target_node = Aele.nodes()[k];
          int ntarget_dof = Adis.num_dof(target_dofset_B, target_node);

          for (int kdof = 0; kdof < ntarget_dof; ++kdof)
          {
            int col = Adis.dof(target_dofset_B, target_node, kdof);

            // multiply the two shape functions
            double prod = lmval_B(j) * source_val_A(k) * jac * wgt;

            // dof to dof
            if (jdof == kdof)
            {
              if (abs(prod) > VOLMORTARINTTOL) mmatrix_B.assemble(prod, row, col);
              if (abs(prod) > VOLMORTARINTTOL) dmatrix_B.assemble(prod, row, row);
            }
          }
        }
      }
    }

  }  // end gp loop
}


/*----------------------------------------------------------------------*
 |  possible source/target element pairs                       farah 01/14|
 *----------------------------------------------------------------------*/
// source quad4
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::quad4,
    Core::FE::CellType::quad4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::quad4,
    Core::FE::CellType::tri3>;

// source tri3
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tri3,
    Core::FE::CellType::quad4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tri3,
    Core::FE::CellType::tri3>;

// source hex8
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex8,
    Core::FE::CellType::tet4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex8,
    Core::FE::CellType::tet10>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex8,
    Core::FE::CellType::hex8>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex8,
    Core::FE::CellType::hex27>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex8,
    Core::FE::CellType::hex20>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex8,
    Core::FE::CellType::pyramid5>;

// source hex20
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex20,
    Core::FE::CellType::tet4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex20,
    Core::FE::CellType::tet10>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex20,
    Core::FE::CellType::hex8>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex20,
    Core::FE::CellType::hex27>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex20,
    Core::FE::CellType::hex20>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex20,
    Core::FE::CellType::pyramid5>;

// source hex27
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex27,
    Core::FE::CellType::tet4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex27,
    Core::FE::CellType::tet10>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex27,
    Core::FE::CellType::hex8>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex27,
    Core::FE::CellType::hex27>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex27,
    Core::FE::CellType::hex20>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::hex27,
    Core::FE::CellType::pyramid5>;

// source tet4
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet4,
    Core::FE::CellType::tet4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet4,
    Core::FE::CellType::tet10>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet4,
    Core::FE::CellType::hex8>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet4,
    Core::FE::CellType::hex27>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet4,
    Core::FE::CellType::hex20>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet4,
    Core::FE::CellType::pyramid5>;

// source tet10
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet10,
    Core::FE::CellType::tet4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet10,
    Core::FE::CellType::tet10>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet10,
    Core::FE::CellType::hex8>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet10,
    Core::FE::CellType::hex27>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet10,
    Core::FE::CellType::hex20>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::tet10,
    Core::FE::CellType::pyramid5>;

// source pyramid 5
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::pyramid5,
    Core::FE::CellType::tet4>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::pyramid5,
    Core::FE::CellType::tet10>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::pyramid5,
    Core::FE::CellType::hex8>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::pyramid5,
    Core::FE::CellType::hex27>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::pyramid5,
    Core::FE::CellType::hex20>;
template class Coupling::VolMortar::VolMortarIntegrator<Core::FE::CellType::pyramid5,
    Core::FE::CellType::pyramid5>;

/*----------------------------------------------------------------------*
 |  ctor (public)                                            farah 06/14|
 *----------------------------------------------------------------------*/
Coupling::VolMortar::ConsInterpolator::ConsInterpolator()
{
  // empty
}


/*----------------------------------------------------------------------*
 |  interpolate (public)                                     farah 06/14|
 *----------------------------------------------------------------------*/
void Coupling::VolMortar::ConsInterpolator::interpolate(Core::Nodes::Node* node,
    Core::LinAlg::SparseMatrix& pmatrix, const Core::FE::Discretization& nodediscret,
    const Core::FE::Discretization& elediscret, std::vector<int>& foundeles,
    std::pair<int, int>& dofset, const Core::LinAlg::Map& P_dofrowmap,
    const Core::LinAlg::Map& P_dofcolmap)
{
  // check ownership
  if (node->owner() != Core::Communication::my_mpi_rank(nodediscret.get_comm())) return;

  const Core::LinAlg::Matrix<3, 1> nodepos = Core::Geo::node_position(*node);

  double dist = 1.0e12;
  int eleid = -1;  // no converged candidate yet
  Core::LinAlg::Matrix<3, 1> AuxXi(Core::LinAlg::Initialization::zero);

  // element loop (brute force)
  for (int found = 0; found < (int)foundeles.size(); ++found)
  {
    bool proj = false;

    // get target element
    Core::Elements::Element* ele = elediscret.g_element(foundeles[found]);

    switch (ele->shape())
    {
      // 2D --------------------------------------------
      case Core::FE::CellType::tri3:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::tri3>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::tri6:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::tri6>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::quad4:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::quad4>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::quad8:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::quad8>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::quad9:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::quad9>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }

      // 3D --------------------------------------------
      case Core::FE::CellType::hex8:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::hex8>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::hex20:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::hex20>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::hex27:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::hex27>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::tet4:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::tet4>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::tet10:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::tet10>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      case Core::FE::CellType::pyramid5:
      {
        proj = cons_interpolator_eval<Core::FE::CellType::pyramid5>(node, ele, pmatrix, nodediscret,
            elediscret, foundeles, found, eleid, dist, AuxXi, nodepos, dofset, P_dofrowmap,
            P_dofcolmap);
        break;
      }
      default:
      {
        FOUR_C_THROW("ERROR: unknown shape!");
        break;
      }
    }  // end switch

    // if node evaluated break ele loop
    if (proj == true)
      break;
    else
      continue;

    break;
  }

  return;
}

/*----------------------------------------------------------------------*
 |  node evaluation                                          farah 02/15|
 *----------------------------------------------------------------------*/
template <Core::FE::CellType distype>
bool Coupling::VolMortar::cons_interpolator_eval(Core::Nodes::Node* node,
    Core::Elements::Element* ele, Core::LinAlg::SparseMatrix& pmatrix,
    const Core::FE::Discretization& nodediscret, const Core::FE::Discretization& elediscret,
    std::vector<int>& foundeles, int& found, int& eleid, double& dist,
    Core::LinAlg::Matrix<3, 1>& AuxXi, const Core::LinAlg::Matrix<3, 1>& nodepos,
    std::pair<int, int>& dofset, const Core::LinAlg::Map& P_dofrowmap,
    const Core::LinAlg::Map& P_dofcolmap)
{
  //! nsource_: number of source element nodes
  static const int n_ = Core::FE::num_nodes(distype);

  constexpr int dim = Core::FE::dim<distype>;
  const auto local = Core::Geo::reference_to_volume_element_coordinates<distype>(*ele, nodepos);

  // no convergence of local newton?
  if (!local and found != ((int)foundeles.size() - 1)) return false;

  // save distance of gp
  if (local and local->norm2() < dist)
  {
    dist = local->norm2();
    eleid = foundeles[found];
    AuxXi.clear();
    for (int d = 0; d < dim; ++d) AuxXi(d) = (*local)(d);
  }

  // Check parameter space mapping
  const bool proj =
      local and Core::Geo::parameter_space_violation(*local, distype) <= parameter_space_tolerance;

  // if node outside --> continue or eval nearest gp
  if (!proj and found != ((int)foundeles.size() - 1)) return false;
  Core::LinAlg::Matrix<dim, 1> xi;
  if (proj)
    xi = *local;
  else
  {
    // node outside of the other discretization: no row, as without candidates
    if (eleid < 0) return true;

    for (int d = 0; d < dim; ++d) xi(d) = AuxXi(d);
    ele = elediscret.g_element(eleid);
  }

  // get values
  Core::LinAlg::Matrix<n_, 1> val;
  Utils::shape_function<distype>(val, xi.data());

  int nsource_dof = nodediscret.num_dof(dofset.first, node);

  // loop over source dofs
  for (int jdof = 0; jdof < nsource_dof; ++jdof)
  {
    const int row = nodediscret.dof(dofset.first, node, jdof);

    if (not P_dofrowmap.my_gid(row)) continue;

    for (int k = 0; k < ele->num_node(); ++k)
    {
      Core::Nodes::Node* bnode = ele->nodes()[k];
      const int col = elediscret.dof(dofset.second, bnode, jdof);

      if (not P_dofcolmap.my_gid(col)) continue;

      const double val2 = val(k);
      // if (abs(val2)>VOLMORTARINTTOL)
      pmatrix.assemble(val2, row, col);
    }
  }

  return true;
}


FOUR_C_NAMESPACE_CLOSE
