// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_COUPLING_VOLMORTAR_INTEGRATOR_HPP
#define FOUR_C_COUPLING_VOLMORTAR_INTEGRATOR_HPP

/*---------------------------------------------------------------------*
 | headers                                                 farah 01/14 |
 *---------------------------------------------------------------------*/
#include "4C_config.hpp"

#include "4C_coupling_volmortar.hpp"
#include "4C_fem_general_utils_gausspoints.hpp"
#include "4C_fem_general_utils_local_connectivity_matrices.hpp"
#include "4C_linalg_fixedsizematrix.hpp"

FOUR_C_NAMESPACE_OPEN

/*---------------------------------------------------------------------*
 | forward declarations                                    farah 01/14 |
 *---------------------------------------------------------------------*/
namespace Core::LinAlg
{
  class SerialDenseVector;
  class SparseMatrix;
}  // namespace Core::LinAlg

namespace Mortar
{
  class IntCell;
}

namespace Coupling::VolMortar
{
  class Cell;

  template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
  class VolMortarIntegrator
  {
   public:
    // constructor
    VolMortarIntegrator(Teuchos::ParameterList& params);

    // destructor
    virtual ~VolMortarIntegrator() = default;

    //! nsource_: number of source element nodes
    static constexpr int nsource_ = Core::FE::num_nodes(distype_source);

    //! ntarget_: number of target element nodes
    static constexpr int ntarget_ = Core::FE::num_nodes(distype_target);

    //! number of space dimensions ("+1" due to considering only interface elements)
    static constexpr int ndim_ = Core::FE::dim<distype_source>;

    /*!
    \brief Initialize Gauss rule (points, weights)

    */
    void initialize_gp(bool integrateele = false, int domain = 0,
        Core::FE::CellType shape = Core::FE::CellType::tet4);

    /*!
    \brief Integrate cell for 2D problems

    */
    void integrate_cells_2d(Core::Elements::Element& source_ele,
        Core::Elements::Element& target_ele, Mortar::IntCell& cell,
        Core::LinAlg::SparseMatrix& dmatrix, Core::LinAlg::SparseMatrix& mmatrix,
        const Core::FE::Discretization& source_dis, const Core::FE::Discretization& target_dis,
        int source_dofset, int target_dofset);

    /*!
    \brief Integrate cell for 3D problems

    */
    void integrate_cells_3d(Core::Elements::Element& Aele, Core::Elements::Element& Bele,
        Coupling::VolMortar::Cell& cell, Core::LinAlg::SparseMatrix& dmatrix_A,
        Core::LinAlg::SparseMatrix& mmatrix_A, Core::LinAlg::SparseMatrix& dmatrix_B,
        Core::LinAlg::SparseMatrix& mmatrix_B, const Core::FE::Discretization& Adis,
        const Core::FE::Discretization& Bdis, int source_dofset_A, int target_dofset_A,
        int source_dofset_B, int target_dofset_B);

    /*!
    \brief Integrate cell for 3D problems

    */
    void integrate_cells_3d_direct_diveregence(Core::Elements::Element& Aele,
        Core::Elements::Element& Bele, Cut::VolumeCell& vc,
        std::shared_ptr<Core::FE::GaussPoints> intpoints, bool switched_conf,
        Core::LinAlg::SparseMatrix& dmatrix_A, Core::LinAlg::SparseMatrix& mmatrix_A,
        Core::LinAlg::SparseMatrix& dmatrix_B, Core::LinAlg::SparseMatrix& mmatrix_B,
        const Core::FE::Discretization& Adis, const Core::FE::Discretization& Bdis,
        int source_dofset_A, int target_dofset_A, int source_dofset_B, int target_dofset_B);

    /*!
    \brief Integrate ele for 3D problems

    */
    void integrate_ele_3d(int domain, Core::Elements::Element& Aele, Core::Elements::Element& Bele,
        Core::LinAlg::SparseMatrix& dmatrix_A, Core::LinAlg::SparseMatrix& mmatrix_A,
        Core::LinAlg::SparseMatrix& dmatrix_B, Core::LinAlg::SparseMatrix& mmatrix_B,
        const Core::FE::Discretization& Adis, const Core::FE::Discretization& Bdis,
        int source_dofset_A, int target_dofset_A, int source_dofset_B, int target_dofset_B);

    /*!
    \brief Integrate ele for 3D problems

    */
    void integrate_ele_based_3d_a_dis(Core::Elements::Element& Aele, std::vector<int>& foundeles,
        Core::LinAlg::SparseMatrix& dmatrix_A, Core::LinAlg::SparseMatrix& mmatrix_A,
        const Core::FE::Discretization& Adiscret, const Core::FE::Discretization& Bdiscret,
        int dofsetA, int dofsetB);

    /*!
    \brief Integrate ele for 3D problems

    */
    void integrate_ele_based_3d_b_dis(Core::Elements::Element& Bele, std::vector<int>& foundeles,
        Core::LinAlg::SparseMatrix& dmatrix_B, Core::LinAlg::SparseMatrix& mmatrix_B,
        const Core::FE::Discretization& Adiscret, const Core::FE::Discretization& Bdiscret,
        int dofsetA, int dofsetB);

    //@}
    int ngp_;                                 // number of Gauss points
    Core::LinAlg::SerialDenseMatrix coords_;  // Gauss point coordinates
    std::vector<double> weights_;             // Gauss point weights

    // input parameter
    DualQuad dualquad_;  // type of quadratic weighting interpolation
    Shapefcn shape_;     // type of test function
  };

  template <Core::FE::CellType distype_source>
  class VolMortarIntegratorEleBased
  {
   public:
    // constructor
    VolMortarIntegratorEleBased(Teuchos::ParameterList& params);

    // destructor
    virtual ~VolMortarIntegratorEleBased() = default;

    //! nsource_: number of source element nodes
    static constexpr int nsource_ = Core::FE::num_nodes(distype_source);

    //! number of space dimensions ("+1" due to considering only interface elements)
    static constexpr int ndim_ = Core::FE::dim<distype_source>;

    /*!
    \brief Initialize Gauss rule (points, weights)

    */
    void initialize_gp();

    /*!
    \brief Integrate ele for 3D problems

    */
    void integrate_ele_based_3d(Core::Elements::Element& source_ele, std::vector<int>& foundeles,
        Core::LinAlg::SparseMatrix& dmatrixA, Core::LinAlg::SparseMatrix& mmatrixA,
        const Core::FE::Discretization& Adiscret, const Core::FE::Discretization& Bdiscret,
        int dofseta, int dofsetb, const Core::LinAlg::Map& PAB_dofrowmap,
        const Core::LinAlg::Map& PAB_dofcolmap);

    //@}
    int ngp_;                                 // number of Gauss points
    Core::LinAlg::SerialDenseMatrix coords_;  // Gauss point coordinates
    std::vector<double> weights_;             // Gauss point weights

    // input parameter
    DualQuad dualquad_;  // type of quadratic weighting interpolation
    Shapefcn shape_;     // type of test function
  };

  //===================================
  template <Core::FE::CellType distype_source, Core::FE::CellType distype_target>
  bool vol_mortar_ele_based_gp(Core::Elements::Element& source_ele,
      Core::Elements::Element* target_ele, std::vector<int>& foundeles, int& found, int& gpid,
      double& jac, double& wgt, double& gpdist,
      const Core::LinAlg::Matrix<Core::FE::dim<distype_source>, 1>& Axi,
      Core::LinAlg::Matrix<3, 1>& AuxXi, const Core::LinAlg::Matrix<3, 1>& globgp, DualQuad& dq,
      Shapefcn& shape, Core::LinAlg::SparseMatrix& dmatrix_A, Core::LinAlg::SparseMatrix& mmatrix_A,
      const Core::FE::Discretization& Adis, const Core::FE::Discretization& Bdis, int dofseta,
      int dofsetb, const Core::LinAlg::Map& PAB_dofrowmap, const Core::LinAlg::Map& PAB_dofcolmap);

  // evaluation of nts approach
  template <Core::FE::CellType distype>
  bool cons_interpolator_eval(Core::Nodes::Node* node, Core::Elements::Element* ele,
      Core::LinAlg::SparseMatrix& pmatrix, const Core::FE::Discretization& nodediscret,
      const Core::FE::Discretization& elediscret, std::vector<int>& foundeles, int& found,
      int& eleid, double& dist, Core::LinAlg::Matrix<3, 1>& AuxXi,
      const Core::LinAlg::Matrix<3, 1>& nodepos, std::pair<int, int>& dofset,
      const Core::LinAlg::Map& P_dofrowmap, const Core::LinAlg::Map& P_dofcolmap);

  //===================================
  // Alternative to VolMortar coupling:
  class ConsInterpolator
  {
   public:
    // constructor
    ConsInterpolator();

    // destructor
    virtual ~ConsInterpolator() = default;

    /*!
    \brief interpolation functionality

    */
    void interpolate(Core::Nodes::Node* node, Core::LinAlg::SparseMatrix& pmatrix_,
        const Core::FE::Discretization& nodediscret, const Core::FE::Discretization& elediscret,
        std::vector<int>& foundeles, std::pair<int, int>& dofset,
        const Core::LinAlg::Map& P_dofrowmap, const Core::LinAlg::Map& P_dofcolmap);
  };

}  // namespace Coupling::VolMortar

FOUR_C_NAMESPACE_CLOSE

#endif
