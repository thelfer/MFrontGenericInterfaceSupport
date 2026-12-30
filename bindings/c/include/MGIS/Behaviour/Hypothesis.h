/*!
 * \file   Hypothesis.h
 * \brief    
 * \author Thomas Helfer
 * \date   02/03/2020
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_HYPOTHESIS_H
#define LIB_MGIS_BEHAVIOUR_HYPOTHESIS_H

#include "MGIS/Config.h"
#include "MGIS/Status.h"

#ifdef __cplusplus
extern "C" {
#endif /*  __cplusplus */

/*!
 * \brief get the space dimension associated with the given modelling
 * hypothesis
 * \param [out] s: space dimension
 * \param [in] h: modelling hypothesis
 */
MGIS_C_EXPORT mgis_status mgis_bv_get_space_dimension(mgis_size_type* const,
                                                      const char* const);
/*!
 * \brief get the size of a symmetric tensor for the given modelling
 * hypothesis
 * \param [out] s: size
 * \param [in] h: modelling hypothesis
 */
MGIS_C_EXPORT mgis_status mgis_bv_get_stensor_size(mgis_size_type* const,
                                                  const char*const);
/*!
 * \brief get the size of a tensor for the given modelling hypothesis
 * \param [out] s: size
 * \param [in] h: modelling hypothesis
 */
MGIS_C_EXPORT mgis_status mgis_bv_get_tensor_size(mgis_size_type* const,
                                                  const char* const);

#ifdef __cplusplus
}  // end of extern "C"
#endif

#endif /* LIB_MGIS_BEHAVIOUR_HYPOTHESIS_H */
