// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_mat_ductile_damage.hpp"

#include "4C_comm_pack_helpers.hpp"
#include "4C_global_data.hpp"
#include "4C_linalg_serialdensematrix.hpp"
#include "4C_linalg_symmetric_tensor.hpp"
#include "4C_mat_material_factory.hpp"
#include "4C_mat_par_bundle.hpp"
#include "4C_mat_trait_plastic.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

FOUR_C_NAMESPACE_OPEN

namespace
{
  std::shared_ptr<Mat::So3Material> create_wrapped_material(const int matid)
  {
    auto material = std::dynamic_pointer_cast<Mat::So3Material>(Mat::factory(matid));
    FOUR_C_ASSERT_ALWAYS(material != nullptr,
        "The material {} wrapped by the ductile damage is no solid material.", matid);
    FOUR_C_ASSERT_ALWAYS(dynamic_cast<const Mat::Trait::Plastic*>(material.get()) != nullptr,
        "The material {} wrapped by the ductile damage is no plastic material.", matid);
    return material;
  }

  std::shared_ptr<Mat::So3Material> clone_wrapped_material(
      const std::shared_ptr<Mat::So3Material>& material)
  {
    return material == nullptr ? nullptr
                               : std::dynamic_pointer_cast<Mat::So3Material>(material->clone());
  }

  //! Triaxiality of the stress of the yield function of a plastic material
  double evaluate_triaxiality(const Mat::Trait::Plastic& plastic_material, const int gp)
  {
    const double equivalent_stress = plastic_material.equivalent_stress(gp);
    return equivalent_stress > 0.0 ? plastic_material.mean_stress(gp) / equivalent_stress : 0.0;
  }

  //! Fracture strain of Johnson and Cook
  double evaluate_fracture_strain(const Mat::PAR::DuctileDamage& params, const double triaxiality,
      const double plastic_strain_rate, const double temperature)
  {
    double fracture_strain = params.d1_ + params.d2_ * std::exp(params.d3_ * triaxiality);
    if (params.d4_ != 0.0)
    {
      fracture_strain *=
          1.0 +
          params.d4_ * std::log(std::max(plastic_strain_rate / params.reference_strain_rate_, 1.0));
    }
    if (params.d5_ != 0.0)
    {
      fracture_strain *= 1.0 + params.d5_ * (temperature - params.reference_temperature_) /
                                   (params.melting_temperature_ - params.reference_temperature_);
    }
    return fracture_strain;
  }

  void add_to_pack(Core::Communication::PackBuffer& data, const auto& states)
  {
    Core::Communication::add_to_pack(data, static_cast<int>(states.size()));
    for (const auto& state : states)
    {
      Core::Communication::add_to_pack(data, state.initiation_indicator);
      Core::Communication::add_to_pack(data, state.plastic_strain);
      Core::Communication::add_to_pack(data, state.triaxiality);
      Core::Communication::add_to_pack(data, state.fracture_strain);
    }
  }

  void extract_from_pack(Core::Communication::UnpackBuffer& buffer, auto& states)
  {
    int size = 0;
    Core::Communication::extract_from_pack(buffer, size);
    states.resize(size);
    for (auto& state : states)
    {
      Core::Communication::extract_from_pack(buffer, state.initiation_indicator);
      Core::Communication::extract_from_pack(buffer, state.plastic_strain);
      Core::Communication::extract_from_pack(buffer, state.triaxiality);
      Core::Communication::extract_from_pack(buffer, state.fracture_strain);
    }
  }
}  // namespace

Mat::PAR::DuctileDamage::DuctileDamage(const Core::Mat::PAR::Parameter::Data& matdata)
    : Parameter(matdata),
      matid_(matdata.parameters.get<int>("MATID")),
      d1_(matdata.parameters.get<double>("D1")),
      d2_(matdata.parameters.get<double>("D2")),
      d3_(matdata.parameters.get<double>("D3")),
      d4_(matdata.parameters.get<double>("D4")),
      d5_(matdata.parameters.get<double>("D5")),
      reference_strain_rate_(matdata.parameters.get<double>("REFERENCE_STRAIN_RATE")),
      reference_temperature_(
          matdata.parameters.get<std::optional<double>>("REFERENCE_TEMPERATURE").value_or(0.0)),
      melting_temperature_(
          matdata.parameters.get<std::optional<double>>("MELTING_TEMPERATURE").value_or(0.0))
{
  if (d5_ != 0.0)
  {
    FOUR_C_ASSERT_ALWAYS(
        matdata.parameters.get<std::optional<double>>("REFERENCE_TEMPERATURE").has_value() &&
            matdata.parameters.get<std::optional<double>>("MELTING_TEMPERATURE").has_value(),
        "The temperature dependence of the fracture strain (D5) needs REFERENCE_TEMPERATURE and "
        "MELTING_TEMPERATURE.");
    FOUR_C_ASSERT_ALWAYS(melting_temperature_ > reference_temperature_,
        "The melting temperature {} has to be larger than the reference temperature {}.",
        melting_temperature_, reference_temperature_);
  }
}

std::shared_ptr<Core::Mat::Material> Mat::PAR::DuctileDamage::create_material()
{
  return std::make_shared<Mat::DuctileDamage>(this);
}

Mat::DuctileDamageType Mat::DuctileDamageType::instance_;

Core::Communication::ParObject* Mat::DuctileDamageType::create(
    Core::Communication::UnpackBuffer& buffer)
{
  auto* material = new Mat::DuctileDamage();
  material->unpack(buffer);
  return material;
}

Mat::DuctileDamage::DuctileDamage(PAR::DuctileDamage* params)
    : params_(params), wrapped_material_(create_wrapped_material(params->matid_))
{
}

Mat::DuctileDamage::DuctileDamage(const DuctileDamage& other)
    : params_(other.params_),
      wrapped_material_(clone_wrapped_material(other.wrapped_material_)),
      converged_state_(other.converged_state_),
      current_state_(other.current_state_)
{
}

Mat::DuctileDamage& Mat::DuctileDamage::operator=(const DuctileDamage& other)
{
  if (this != &other)
  {
    params_ = other.params_;
    wrapped_material_ = clone_wrapped_material(other.wrapped_material_);
    converged_state_ = other.converged_state_;
    current_state_ = other.current_state_;
  }
  return *this;
}

void Mat::DuctileDamage::pack(Core::Communication::PackBuffer& data) const
{
  Core::Communication::add_to_pack(data, unique_par_object_id());

  // matid, -1 in post-process mode
  const int matid = params_ != nullptr ? params_->id() : -1;
  Core::Communication::add_to_pack(data, matid);

  Core::Communication::PotentiallyUnusedBufferScope material_scope{data};
  if (params_ != nullptr)  // materials are not accessible in post-process mode
  {
    add_to_pack(data, converged_state_);
    add_to_pack(data, current_state_);
    wrapped_material_->pack(data);
  }
}

void Mat::DuctileDamage::unpack(Core::Communication::UnpackBuffer& buffer)
{
  params_ = nullptr;

  Core::Communication::extract_and_assert_id(buffer, unique_par_object_id());

  int matid;
  Core::Communication::extract_from_pack(buffer, matid);
  if (Global::Problem::instance()->materials() != nullptr and
      Global::Problem::instance()->materials()->num() != 0)
  {
    const int probinst = Global::Problem::instance()->materials()->get_read_from_problem();
    Core::Mat::PAR::Parameter* mat =
        Global::Problem::instance(probinst)->materials()->parameter_by_id(matid);
    FOUR_C_ASSERT_ALWAYS(mat->type() == material_type(),
        "Type of parameter material {} does not fit to calling type {}", mat->type(),
        material_type());
    params_ = static_cast<PAR::DuctileDamage*>(mat);
  }

  Core::Communication::PotentiallyUnusedBufferScope material_scope{buffer};
  if (params_ != nullptr)  // materials are not accessible in post-process mode
  {
    extract_from_pack(buffer, converged_state_);
    extract_from_pack(buffer, current_state_);
    wrapped_material_ = create_wrapped_material(params_->matid_);
    wrapped_material_->unpack(buffer);
  }
}

std::shared_ptr<Core::Mat::Material> Mat::DuctileDamage::clone() const
{
  return std::make_shared<DuctileDamage>(*this);
}

void Mat::DuctileDamage::evaluate(const Core::LinAlg::Tensor<double, 3, 3>* defgrad,
    const Core::LinAlg::SymmetricTensor<double, 3, 3>& glstrain,
    const Teuchos::ParameterList& params, const EvaluationContext<3>& context,
    Core::LinAlg::SymmetricTensor<double, 3, 3>& stress,
    Core::LinAlg::SymmetricTensor<double, 3, 3, 3, 3>& cmat, const int gp, const int eleGID)
{
  // the criterion is passive, i.e., the stress is the one of the wrapped material
  wrapped_material_->evaluate(defgrad, glstrain, params, context, stress, cmat, gp, eleGID);

  const GaussPointState& converged = converged_state_[gp];
  GaussPointState& state = current_state_[gp];
  state = converged;

  const auto& plastic_material = dynamic_cast<const Trait::Plastic&>(*wrapped_material_);
  state.triaxiality = evaluate_triaxiality(plastic_material, gp);
  state.plastic_strain = plastic_material.equivalent_plastic_strain(gp);
  const double plastic_strain_increment = state.plastic_strain - converged.plastic_strain;

  // the fracture strain matters only for plastic flow, e.g., it may be negative for a large
  // triaxiality, which an elastic material point may reach
  if (plastic_strain_increment <= 0.0) return;

  const double plastic_strain_rate = [&]()
  {
    if (params_->d4_ == 0.0) return 0.0;
    FOUR_C_ASSERT_ALWAYS(context.time_step_size != nullptr,
        "The strain rate dependence of the fracture strain needs the time step size.");
    return plastic_strain_increment / *context.time_step_size;
  }();
  const double temperature = params.isParameter("temperature") ? params.get<double>("temperature")
                                                               : params_->reference_temperature_;
  state.fracture_strain =
      evaluate_fracture_strain(*params_, state.triaxiality, plastic_strain_rate, temperature);
  FOUR_C_ASSERT_ALWAYS(state.fracture_strain > 0.0,
      "The fracture strain {} at Gauss point {} of element {} with triaxiality {} is not "
      "positive.",
      state.fracture_strain, gp, eleGID, state.triaxiality);

  state.initiation_indicator += plastic_strain_increment / state.fracture_strain;
}

void Mat::DuctileDamage::setup(const int numgp, const Discret::Elements::Fibers& fibers,
    const std::optional<Discret::Elements::CoordinateSystem>& coord_system)
{
  wrapped_material_->setup(numgp, fibers, coord_system);
  converged_state_.assign(numgp, GaussPointState{});
  current_state_ = converged_state_;
}

void Mat::DuctileDamage::update()
{
  wrapped_material_->update();
  converged_state_ = current_state_;
}

void Mat::DuctileDamage::reset_step()
{
  wrapped_material_->reset_step();
  current_state_ = converged_state_;
}

void Mat::DuctileDamage::register_output_data_names(
    std::unordered_map<std::string, int>& names_and_size) const
{
  wrapped_material_->register_output_data_names(names_and_size);
  names_and_size["initiation_indicator"] = 1;
  names_and_size["stress_triaxiality"] = 1;
  names_and_size["fracture_strain"] = 1;
}

bool Mat::DuctileDamage::evaluate_output_data(
    const std::string& name, Core::LinAlg::SerialDenseMatrix& data) const
{
  const auto output = [&](const auto& quantity)
  {
    for (int gp = 0; gp < data.numRows(); ++gp) data(gp, 0) = quantity(converged_state_[gp]);
    return true;
  };

  // the output follows the update, i.e., the converged state is the one of the current step
  if (name == "initiation_indicator")
    return output([](const GaussPointState& state) { return state.initiation_indicator; });
  if (name == "stress_triaxiality")
    return output([](const GaussPointState& state) { return state.triaxiality; });
  if (name == "fracture_strain")
    return output([](const GaussPointState& state) { return state.fracture_strain; });
  return wrapped_material_->evaluate_output_data(name, data);
}

Mat::Trait::ThermoSolid& Mat::DuctileDamage::wrapped_thermo_solid_material() const
{
  auto* thermo_solid_material = dynamic_cast<Trait::ThermoSolid*>(wrapped_material_.get());
  FOUR_C_ASSERT_ALWAYS(thermo_solid_material != nullptr,
      "The material wrapped by the ductile damage is no thermo-solid material.");
  return *thermo_solid_material;
}

FOUR_C_NAMESPACE_CLOSE
