/*!
 * \file   bindings/julia/src/Behaviour.cxx
 * \brief
 * \author Thomas Helfer
 * \date   14/05/2019
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <jlcxx/jlcxx.hpp>
#include <jlcxx/const_array.hpp>
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Julia/JuliaUtilities.hxx"

namespace jlcxx {

  //! \brief
  template <>
  struct SuperType<mgis::behaviour::Behaviour> {
    using type = mgis::behaviour::BehaviourDescription;
  };

}  // end of namespace jlcxx

void declareBehaviour(jlcxx::Module &m) {
  using mgis::behaviour::Behaviour;
  using mgis::behaviour::BehaviourDescription;
  using mgis::behaviour::FiniteStrainBehaviourOptions;
  using mgis::behaviour::Hypothesis;
  using mgis::julia::SharedBehaviour;
  //
  void (*setParameter1)(const Behaviour &, const std::string &, const double) =
      &mgis::behaviour::setParameter;
  void (*setParameter2)(const Behaviour &, const std::string &, const int) =
      &mgis::behaviour::setParameter;
  double (*getParameterDefaultValue1)(const BehaviourDescription &,
                                      const std::string &) =
      &mgis::behaviour::getParameterDefaultValue<double>;
  int (*getParameterDefaultValue2)(const BehaviourDescription &,
                                   const std::string &) =
      &mgis::behaviour::getParameterDefaultValue<int>;
  unsigned short (*getParameterDefaultValue3)(const BehaviourDescription &,
                                              const std::string &) =
      &mgis::behaviour::getParameterDefaultValue<unsigned short>;
  bool (*hasBounds)(const BehaviourDescription &, const std::string &) =
      mgis::behaviour::hasBounds;
  bool (*hasLowerBound)(const BehaviourDescription &, const std::string &) =
      mgis::behaviour::hasLowerBound;
  bool (*hasUpperBound)(const BehaviourDescription &, const std::string &) =
      mgis::behaviour::hasUpperBound;
  bool (*hasPhysicalBounds)(const BehaviourDescription &, const std::string &) =
      mgis::behaviour::hasPhysicalBounds;
  bool (*hasLowerPhysicalBound)(const BehaviourDescription &,
                                const std::string &) =
      mgis::behaviour::hasLowerPhysicalBound;
  bool (*hasUpperPhysicalBound)(const BehaviourDescription &,
                                const std::string &) =
      mgis::behaviour::hasUpperPhysicalBound;
  //!
  m.add_bits<FiniteStrainBehaviourOptions::StressMeasure>(
      "FiniteStrainBehaviourOptionsStressMeasure");
  m.set_const("Cauchy", FiniteStrainBehaviourOptions::CAUCHY);
  m.set_const("CAUCHY", FiniteStrainBehaviourOptions::CAUCHY);
  m.set_const("PK1", FiniteStrainBehaviourOptions::PK1);
  m.set_const("FirstPiolaKirchhoffStress", FiniteStrainBehaviourOptions::PK1);
  m.set_const("PK2", FiniteStrainBehaviourOptions::PK2);
  m.set_const("SecondPiolaKirchhoffStress", FiniteStrainBehaviourOptions::PK2);
  //!
  m.add_bits<FiniteStrainBehaviourOptions::TangentOperator>(
      "FiniteStrainBehaviourOptionsTangentOperator");
  m.set_const("DSIG_DF", FiniteStrainBehaviourOptions::DSIG_DF);
  m.set_const("DCAUCHY_DF", FiniteStrainBehaviourOptions::DSIG_DF);
  m.set_const("DPK1_DF", FiniteStrainBehaviourOptions::DPK1_DF);
  m.set_const("DS_DEGL", FiniteStrainBehaviourOptions::DS_DEGL);
  m.set_const("DPK2_DEGL", FiniteStrainBehaviourOptions::DS_DEGL);
  m.set_const("DTAU_DDF", FiniteStrainBehaviourOptions::DTAU_DDF);
  //!
  m.add_bits<Behaviour::Symmetry>("BehaviourSymmetry");
  m.set_const("ISOTROPIC", Behaviour::ISOTROPIC);
  m.set_const("Isotropic", Behaviour::ISOTROPIC);
  m.set_const("ORTHOTROPIC", Behaviour::ORTHOTROPIC);
  m.set_const("Orthotropic", Behaviour::ORTHOTROPIC);
  //!
  m.add_type<FiniteStrainBehaviourOptions>("FiniteStrainBehaviourOptions")
      .method("get_stress_measure",
              [](const FiniteStrainBehaviourOptions &o) noexcept {
                return o.stress_measure;
              })
      .method(
          "set_stress_measure!",
          [](FiniteStrainBehaviourOptions &o,
             const FiniteStrainBehaviourOptions::StressMeasure &s) noexcept {
            o.stress_measure = s;
          })
      .method("get_tangent_operator",
              [](const FiniteStrainBehaviourOptions &o) noexcept {
                return o.tangent_operator;
              })
      .method(
          "set_tangent_operator!",
          [](FiniteStrainBehaviourOptions &o,
             const FiniteStrainBehaviourOptions::TangentOperator &to) noexcept {
            o.tangent_operator = to;
          });
  //
  m.add_bits<Behaviour::BehaviourType>("BehaviourType");
  m.set_const("GENERALBEHAVIOUR", Behaviour::GENERALBEHAVIOUR);
  m.set_const("GeneralBehaviour", Behaviour::GENERALBEHAVIOUR);
  m.set_const("STANDARDSTRAINBASEDBEHAVIOUR",
              Behaviour::STANDARDSTRAINBASEDBEHAVIOUR);
  m.set_const("StandardStrainBasedBehaviour",
              Behaviour::STANDARDSTRAINBASEDBEHAVIOUR);
  m.set_const("STANDARDFINITESTRAINBEHAVIOUR",
              Behaviour::STANDARDFINITESTRAINBEHAVIOUR);
  m.set_const("StandardFiniteStrainBehaviour",
              Behaviour::STANDARDFINITESTRAINBEHAVIOUR);
  m.set_const("COHESIVEZONEMODEL", Behaviour::COHESIVEZONEMODEL);
  m.set_const("CohesiveZoneModel", Behaviour::COHESIVEZONEMODEL);
  //! kinematic of the behaviour treated
  m.add_bits<Behaviour::Kinematic>("BehaviourKinematic");
  m.set_const("UNDEFINEDKINEMATIC", Behaviour::UNDEFINEDKINEMATIC);
  m.set_const("UndefinedKinematic", Behaviour::UNDEFINEDKINEMATIC);
  m.set_const("SMALLSTRAINKINEMATIC", Behaviour::SMALLSTRAINKINEMATIC);
  m.set_const("SmallStrainKinematic", Behaviour::SMALLSTRAINKINEMATIC);
  m.set_const("COHESIVEZONEKINEMATIC", Behaviour::COHESIVEZONEKINEMATIC);
  m.set_const("CohesiveZoneKinematic", Behaviour::COHESIVEZONEKINEMATIC);
  m.set_const("FINITESTRAINKINEMATIC_ETO_PK1",
              Behaviour::FINITESTRAINKINEMATIC_ETO_PK1);
  m.set_const("FiniteStrainKinematic_ETO_PK1",
              Behaviour::FINITESTRAINKINEMATIC_ETO_PK1);
  m.set_const("FINITESTRAINKINEMATIC_F_CAUCHY",
              Behaviour::FINITESTRAINKINEMATIC_F_CAUCHY);
  m.set_const("FiniteStrainKinematic_F_CAUCHY",
              Behaviour::FINITESTRAINKINEMATIC_F_CAUCHY);
  //
  m.add_type<BehaviourDescription>("BehaviourDescription");
  m.add_type<Behaviour>("Behaviour",
                        jlcxx::julia_base_type<BehaviourDescription>())
      .method("get_library",
              [](const Behaviour &b) noexcept { return b.library; })
      .method("get_behaviour",
              [](const Behaviour &b) noexcept { return b.behaviour; })
      .method("get_hypothesis",
              [](const Behaviour &b) noexcept { return b.hypothesis; })
      .method("get_function",
              [](const Behaviour &b) noexcept { return b.function; })
      .method("get_source",
              [](const Behaviour &b) noexcept { return b.source; })
      .method("get_tfel_version",
              [](const Behaviour &b) noexcept { return b.tfel_version; })
      .method("get_behaviour_type",
              [](const Behaviour &b) noexcept { return b.btype; })
      .method("get_symmetry",
              [](const Behaviour &b) noexcept { return b.symmetry; })
      .method("get_kinematic",
              [](const Behaviour &b) noexcept { return b.kinematic; })
      .method("get_material_properties",
              [](const Behaviour &b) { return b.mps; })
      .method("get_internal_state_variables",
              [](const Behaviour &b) { return b.isvs; })
      .method("get_external_state_variables",
              [](const Behaviour &b) { return b.esvs; })
      .method("get_parameters", [](const Behaviour &b) { return b.params; });
  //
  // the loaded behaviour is shared by the objects built from it
  m.add_type<SharedBehaviour>("SharedBehaviour",
                              jlcxx::julia_base_type<Behaviour>());
  m.method("load",
           [](const std::string& l, const std::string& b, const Hypothesis h) {
             return SharedBehaviour(mgis::behaviour::load(l, b, h));
           });
  m.method("load",
           [](const FiniteStrainBehaviourOptions& o, const std::string& l,
              const std::string& b, const Hypothesis h) {
             return SharedBehaviour(mgis::behaviour::load(o, l, b, h));
           });
  m.method("set_parameter!", setParameter1);
  m.method("set_integer_parameter!", setParameter2);
  m.method("set_unsigned_short_parameter!",
           [](const Behaviour &b, const std::string &n, const unsigned int v) {
             mgis::behaviour::setParameter(b, n,
                                           static_cast<unsigned short>(v));
           });
  m.method("get_parameter_default_value", getParameterDefaultValue1);
  m.method("get_integer_parameter_default_value", getParameterDefaultValue2);
  m.method("get_unsigned_short_parameter_default_value",
           getParameterDefaultValue3);
  m.method("has_bounds", hasBounds);
  m.method("has_lower_bound", hasLowerBound);
  m.method("has_upper_bound", hasUpperBound);
  m.method("get_lower_bound",
           [](const BehaviourDescription &d, const std::string &n) {
             return static_cast<double>(mgis::behaviour::getLowerBound(d, n));
           });
  m.method("get_upper_bound",
           [](const BehaviourDescription &d, const std::string &n) {
             return static_cast<double>(mgis::behaviour::getUpperBound(d, n));
           });
  m.method("has_physical_bounds", hasPhysicalBounds);
  m.method("has_lower_physical_bound", hasLowerPhysicalBound);
  m.method("has_upper_physical_bound", hasUpperPhysicalBound);
  m.method("get_lower_physical_bound", [](const BehaviourDescription &d,
                                          const std::string &n) {
    return static_cast<double>(mgis::behaviour::getLowerPhysicalBound(d, n));
  });
  m.method("get_upper_physical_bound", [](const BehaviourDescription &d,
                                          const std::string &n) {
    return static_cast<double>(mgis::behaviour::getUpperPhysicalBound(d, n));
  });

}  // end of declareBehaviour
