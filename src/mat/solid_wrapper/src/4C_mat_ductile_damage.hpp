// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_MAT_DUCTILE_DAMAGE_HPP
#define FOUR_C_MAT_DUCTILE_DAMAGE_HPP

#include "4C_config.hpp"

#include "4C_comm_parobjectfactory.hpp"
#include "4C_mat_trait_thermo_solid.hpp"
#include "4C_material_parameter_base.hpp"

#include <memory>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Mat
{
  namespace PAR
  {
    //! Parameters of the ductile damage of a wrapped plastic solid material
    class DuctileDamage : public Core::Mat::PAR::Parameter
    {
     public:
      explicit DuctileDamage(const Core::Mat::PAR::Parameter::Data& matdata);

      std::shared_ptr<Core::Mat::Material> create_material() override;

      //! material id of the wrapped plastic solid material
      const int matid_;

      //! parameters of the fracture strain eps_f = [d1 + d2 exp(d3 triaxiality)] [1 + d4
      //! ln max(rate / reference rate, 1)] [1 + d5 (T - T_0) / (T_m - T_0)] (Johnson-Cook)
      const double d1_;
      const double d2_;
      const double d3_;
      const double d4_;
      const double d5_;

      //! reference plastic strain rate of the fracture strain
      const double reference_strain_rate_;

      //! reference temperature T_0 of the fracture strain (only needed for d5 != 0)
      const double reference_temperature_;

      //! melting temperature T_m of the fracture strain (only needed for d5 != 0)
      const double melting_temperature_;
    };
  }  // namespace PAR

  class DuctileDamageType : public Core::Communication::ParObjectType
  {
   public:
    std::string name() const override { return "DuctileDamageType"; }

    static DuctileDamageType& instance() { return instance_; };

    Core::Communication::ParObject* create(Core::Communication::UnpackBuffer& buffer) override;

   private:
    static DuctileDamageType instance_;
  };

  /*!
   * @brief Ductile damage initiation criterion of a wrapped plastic solid material
   *
   * The damage initiates as soon as the indicator \f$H = \int \mathrm{d}\bar{\varepsilon}_p /
   * \varepsilon_f\f$ reaches one, with the equivalent plastic strain \f$\bar{\varepsilon}_p\f$ of
   * the wrapped material and the fracture strain of Johnson and Cook (1985)
   * \f[ \varepsilon_f = \left[d_1 + d_2 \exp(d_3 \eta)\right] \left[1 + d_4 \ln\max\left(
   * \frac{\dot{\bar{\varepsilon}}_p}{\dot{\varepsilon}_0}, 1\right)\right] \left[1 + d_5
   * \frac{T - T_0}{T_m - T_0}\right] \f]
   * with the triaxiality \f$\eta = \mathrm{tr}\,\mathbf{M} / (3 \bar{\sigma})\f$ of the Mandel
   * stress \f$\mathbf{M}\f$ and the equivalent stress \f$\bar{\sigma}\f$ of the yield function
   * of the wrapped material, e.g., von Mises or Hill. The indicator is integrated with the backward
   * Euler scheme, i.e., with the fracture strain at the end of each step with plastic flow.
   *
   * The criterion is passive so far: the stress does not degrade, i.e., the material behaves
   * exactly like the wrapped material, and the indicator is only an output. The wrapped material
   * has to provide its equivalent plastic strain, its equivalent stress and its mean stress
   * (Trait::Plastic). The material is a thermo-solid
   * material if the wrapped material is one.
   */
  class DuctileDamage : public Trait::ThermoSolid
  {
   public:
    DuctileDamage() = default;

    explicit DuctileDamage(PAR::DuctileDamage* params);

    DuctileDamage(const DuctileDamage& other);

    DuctileDamage& operator=(const DuctileDamage& other);

    [[nodiscard]] int unique_par_object_id() const override
    {
      return DuctileDamageType::instance().unique_par_object_id();
    }

    void pack(Core::Communication::PackBuffer& data) const override;

    void unpack(Core::Communication::UnpackBuffer& buffer) override;

    [[nodiscard]] Core::Materials::MaterialType material_type() const override
    {
      return Core::Materials::m_ductile_damage;
    }

    [[nodiscard]] std::shared_ptr<Core::Mat::Material> clone() const override;

    [[nodiscard]] Core::Mat::PAR::Parameter* parameter() const override { return params_; }

    [[nodiscard]] double density() const override { return wrapped_material_->density(); }

    [[nodiscard]] double density(int gp) const override { return wrapped_material_->density(gp); }

    void evaluate(const Core::LinAlg::Tensor<double, 3, 3>* defgrad,
        const Core::LinAlg::SymmetricTensor<double, 3, 3>& glstrain,
        const Teuchos::ParameterList& params, const EvaluationContext<3>& context,
        Core::LinAlg::SymmetricTensor<double, 3, 3>& stress,
        Core::LinAlg::SymmetricTensor<double, 3, 3, 3, 3>& cmat, int gp, int eleGID) override;

    [[nodiscard]] double strain_energy(const Core::LinAlg::SymmetricTensor<double, 3, 3>& glstrain,
        const EvaluationContext<3>& context, int gp, int eleGID) const override
    {
      return wrapped_material_->strain_energy(glstrain, context, gp, eleGID);
    }

    double evaluate_cauchy_n_dir_and_derivatives(const Core::LinAlg::Tensor<double, 3, 3>& defgrd,
        const Core::LinAlg::Tensor<double, 3>& n, const Core::LinAlg::Tensor<double, 3>& dir,
        Core::LinAlg::Matrix<3, 1>* d_cauchyndir_dn, Core::LinAlg::Matrix<3, 1>* d_cauchyndir_ddir,
        Core::LinAlg::Matrix<9, 1>* d_cauchyndir_dF, Core::LinAlg::Matrix<9, 9>* d2_cauchyndir_dF2,
        Core::LinAlg::Matrix<9, 3>* d2_cauchyndir_dF_dn,
        Core::LinAlg::Matrix<9, 3>* d2_cauchyndir_dF_ddir, const EvaluationContext<3>& context,
        int eleGID, const double* concentration) override
    {
      return wrapped_material_->evaluate_cauchy_n_dir_and_derivatives(defgrd, n, dir,
          d_cauchyndir_dn, d_cauchyndir_ddir, d_cauchyndir_dF, d2_cauchyndir_dF2,
          d2_cauchyndir_dF_dn, d2_cauchyndir_dF_ddir, context, eleGID, concentration);
    }

    void evaluate_linearization_od(const Core::LinAlg::Tensor<double, 3, 3>& defgrd,
        double concentration, Core::LinAlg::Matrix<9, 1>& d_F_dx) override
    {
      wrapped_material_->evaluate_linearization_od(defgrd, concentration, d_F_dx);
    }

    void valid_kinematics(Solid::KinemType kinem) override
    {
      wrapped_material_->valid_kinematics(kinem);
    }

    void setup(int numgp, const Discret::Elements::Fibers& fibers,
        const std::optional<Discret::Elements::CoordinateSystem>& coord_system) override;

    void post_setup(const Teuchos::ParameterList& params, int eleGID) override
    {
      wrapped_material_->post_setup(params, eleGID);
    }

    void update() override;

    bool uses_extended_update() override { return wrapped_material_->uses_extended_update(); }

    void update(const Core::LinAlg::Tensor<double, 3, 3>& defgrd, int gp,
        const Teuchos::ParameterList& params, const EvaluationContext<3>& context,
        int eleGID) override
    {
      wrapped_material_->update(defgrd, gp, params, context, eleGID);
    }

    void reset_step() override;

    void store_history(int timestep) override { wrapped_material_->store_history(timestep); }

    void set_history(int timestep) override { wrapped_material_->set_history(timestep); }

    void vis_names(std::map<std::string, int>& names) const override
    {
      wrapped_material_->vis_names(names);
    }

    bool vis_data(const std::string& name, std::vector<double>& data, int numgp) const override
    {
      return wrapped_material_->vis_data(name, data, numgp);
    }

    bool vis_data(
        const std::string& name, std::vector<double>& data, int numgp, int eleId) const override
    {
      return wrapped_material_->vis_data(name, data, numgp, eleId);
    }

    void register_output_data_names(
        std::unordered_map<std::string, int>& names_and_size) const override;

    bool evaluate_output_data(
        const std::string& name, Core::LinAlg::SerialDenseMatrix& data) const override;

    //! @name Thermo-solid interface of the wrapped material, only available if it is a thermo-solid
    //! material
    //! @{
    Core::LinAlg::SymmetricTensor<double, 3, 3> evaluate_d_stress_d_scalar(
        const Core::LinAlg::Tensor<double, 3, 3>& defgrad,
        const Core::LinAlg::SymmetricTensor<double, 3, 3>& glstrain,
        const Teuchos::ParameterList& params, const EvaluationContext<3>& context, int gp,
        int eleGID) override
    {
      return wrapped_thermo_solid_material().evaluate_d_stress_d_scalar(
          defgrad, glstrain, params, context, gp, eleGID);
    }

    [[nodiscard]] std::vector<Core::LinAlg::SymmetricTensor<double, 3, 3>>
    evaluate_d_stress_d_scalars(const Core::LinAlg::Tensor<double, 3, 3>& defgrad,
        const Core::LinAlg::SymmetricTensor<double, 3, 3>& glstrain,
        const Teuchos::ParameterList& params, const EvaluationContext<3>& context, int num_scalars,
        int gp, int eleGID) override
    {
      return wrapped_thermo_solid_material().evaluate_d_stress_d_scalars(
          defgrad, glstrain, params, context, num_scalars, gp, eleGID);
    }

    [[nodiscard]] StressTemperatureModulus evaluate_stress_temperature_modulus(double temperature,
        const DeformationState& deformation_state, const EvaluationContext<3>& context, int gp,
        int eleGID) override
    {
      return wrapped_thermo_solid_material().evaluate_stress_temperature_modulus(
          temperature, deformation_state, context, gp, eleGID);
    }

    //! Internal dissipation of the wrapped material, e.g., the plastic dissipation
    [[nodiscard]] InternalDissipation evaluate_internal_dissipation(double temperature,
        const DeformationState& deformation_state, const EvaluationContext<3>& context, int gp,
        int eleGID) override
    {
      return wrapped_thermo_solid_material().evaluate_internal_dissipation(
          temperature, deformation_state, context, gp, eleGID);
    }
    //! @}

    //! Return the damage initiation indicator of the last evaluation at Gauss point @p gp
    [[nodiscard]] double initiation_indicator(int gp) const
    {
      return current_state_[gp].initiation_indicator;
    }

    //! Return whether the damage initiated at Gauss point @p gp in the last evaluation
    [[nodiscard]] bool is_initiated(int gp) const { return initiation_indicator(gp) >= 1.0; }

   private:
    //! Return the wrapped material as thermo-solid material or throw if it is none
    [[nodiscard]] Trait::ThermoSolid& wrapped_thermo_solid_material() const;

    //! Damage state of a Gauss point
    struct GaussPointState
    {
      //! integral of the plastic strain increments over the fracture strain
      double initiation_indicator = 0.0;

      //! equivalent plastic strain of the wrapped material
      double plastic_strain = 0.0;

      //! triaxiality of the stress of the yield function of the wrapped material
      double triaxiality = 0.0;

      //! fracture strain of the last step with plastic flow, zero before
      double fracture_strain = 0.0;
    };

    PAR::DuctileDamage* params_ = nullptr;

    std::shared_ptr<So3Material> wrapped_material_;

    //! damage state of the last converged step
    std::vector<GaussPointState> converged_state_;

    //! damage state of the last evaluation
    std::vector<GaussPointState> current_state_;
  };
}  // namespace Mat

FOUR_C_NAMESPACE_CLOSE

#endif
