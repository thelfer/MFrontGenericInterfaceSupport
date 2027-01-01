/*!
 * \file   MGIS/Function/FunctionConcept.ixx
 * \brief Implementation of the helpers associated with the `FunctionConcept`
 * concept.
 * \author Thomas Helfer
 * \date   14/05/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_FUNCTION_FUNCTIONCONCEPT_IXX
#define LIB_MGIS_FUNCTION_FUNCTIONCONCEPT_IXX

#include "MGIS/Context.hxx"
#include "MGIS/Function/Algorithms.hxx"

namespace mgis::function::internals {

  //! \brief forwards the call to the `getSpace` function of the function
  template <FunctionConcept FunctionType>
  constexpr decltype(auto) disambiguateGetSpace(const FunctionType& f)  //
      requires(!EvaluatorConcept<FunctionType>) {
    return getSpace(f);
  }  // end of disambiguateGetSpace

  //! \brief forwards the call to the `getNumberOfComponents` function
  template <FunctionConcept FunctionType>
  constexpr mgis::size_type disambiguateGetNumberOfComponents(
      const FunctionType& f)  //
      requires(!EvaluatorConcept<FunctionType>) {
    return getNumberOfComponents(f);
  }  // end of disambiguateGetNumberOfComponents

}  // end of namespace mgis::function::internals

namespace mgis::function {

  /*!
   * \brief implementation of the `operator|` which assigns the values computed
   * by an evaluator to the values of a function
   *
   * \note the errors detected during the assignment are reported by a default
   * constructed `Context` object, which is not returned to the caller.
   */
  template <EvaluatorConcept EvaluatorType,
            ViewableFunctionArgumentConcept FunctionType>
  bool operator|(EvaluatorType e, FunctionType&& f) requires(
      std::same_as<evaluator_space<EvaluatorType>,
                   function_space<std::decay_t<FunctionType>>>) {
    Context ctx;
    if constexpr (LightweightFunctionConcept<std::decay_t<FunctionType>>) {
      auto tmp = f;  // always make a copy to allow using rvalues
      return assign(ctx, tmp, e);
    } else {
      return assign(ctx, f, e);
    }
  }  // end of operator |

}  // end of namespace mgis::function

#endif /* LIB_MGIS_FUNCTION_FUNCTIONCONCEPT_IXX */
