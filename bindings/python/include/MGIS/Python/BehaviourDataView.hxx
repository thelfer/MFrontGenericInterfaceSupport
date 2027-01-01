/*!
 * \file   bindings/python/include/MGIS/Python/BehaviourDataView.hxx
 * \brief  This file declares the view of a behaviour data exposed in python.
 * \date   30/11/2026
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_PYTHON_BEHAVIOURDATAVIEW_HXX
#define LIB_MGIS_PYTHON_BEHAVIOURDATAVIEW_HXX

#include <pybind11/pybind11.h>
#include "MGIS/Behaviour/BehaviourDataView.hxx"

namespace mgis::python {

  /*!
   * \brief view of a behaviour data, as returned by `make_view` in python.
   *
   * The view holds the behaviour data: the data lives as long as the view, and
   * its layout can be checked against the behaviour given with the view.
   */
  struct BehaviourDataView : mgis::behaviour::BehaviourDataView {
    //! \brief behaviour data viewed
    pybind11::object data;
  };  // end of struct BehaviourDataView

}  // end of namespace mgis::python

#endif /* LIB_MGIS_PYTHON_BEHAVIOURDATAVIEW_HXX */
