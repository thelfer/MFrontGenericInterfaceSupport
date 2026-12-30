/*!
 * \file   include/MGIS/StorageMode.hxx
 * \brief
 * \author Thomas Helfer
 * \date   17/02/2021
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_STORAGEMODE_HXX
#define LIB_MGIS_STORAGEMODE_HXX

namespace mgis {

  /*!
   * \brief storage option for a non uniform material property or non
   * uniform external state variable.
   */
  enum struct StorageMode {
    LOCAL_STORAGE,    //!< \brief use `std::vector` to store the data
    EXTERNAL_STORAGE  //!< \brief use `std::span`  to store the data
  };                  // end of StorageMode

}  // namespace mgis

#endif /* LIB_MGIS_STORAGEMODE_HXX */
