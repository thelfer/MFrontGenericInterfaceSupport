/*!
 * \file   include/MGIS/Behaviour/RotationMatrix.hxx
 * \brief
 * \author Thomas Helfer
 * \date   15/02/2021
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_ROTATIONMATRIX_HXX
#define LIB_MGIS_BEHAVIOUR_ROTATIONMATRIX_HXX

#include <span>
#include <array>
#include <vector>
#include "MGIS/Config.hxx"
#include "MGIS/StorageMode.hxx"

namespace mgis::behaviour {

  /*!
   * \brief an helper structure to store a material axis.
   *
   * In 2D, a material axis is represented either by:
   *
   * - an array of 2 values
   * - an array of 2 x n values where n is the number of integration points.
   *
   * In 3D, a material axis is represented either by:
   *
   * - an array of 3 values
   * - an array of 3 x n values where n is the number of integration points.
   */
  struct MGIS_EXPORT MaterialAxisStorage {
    //! \brief constructor from an external array
    MaterialAxisStorage(const std::span<const mgis::real> &,
                        const mgis::StorageMode &);
    /*!
     * \brief constructor from a temporary
     * \param[in] values: values to be stored
     */
    MaterialAxisStorage(std::vector<mgis::real> &&);
    /*!
     * \brief copy constructor
     * \note if the values are stored locally, the copy refers to its own
     * values
     */
    MaterialAxisStorage(const MaterialAxisStorage &);
    //! \brief destructor
    ~MaterialAxisStorage();

   private:
    //! \brief internal storage, if required
    std::vector<mgis::real> a_values;

   public:
    //! \brief description of the material axis
    const std::span<const mgis::real> a;
  };  // end of struct MaterialAxisStorage

  /*!
   * \brief a structure to represent a 2D rotation matrix
   * \note a rotation matrix can be represented by:
   * - an array of 2 values
   * - an array of 2 x n values where n is the number of integration points
   */
  struct MGIS_EXPORT RotationMatrix2D : public MaterialAxisStorage {
    /*!
     * \brief constructor from an external array
     * \param[in] v: values defining the first material axis
     * \param[in] s: storage mode used for the first material axis
     */
    RotationMatrix2D(const std::span<const mgis::real> &,
                     const mgis::StorageMode &);
    //! \brief destructor
    ~RotationMatrix2D();
  };  // end of struct RotationMatrix2D

  //! \brief a structure to represent a 3D rotation matrix
  struct MGIS_EXPORT RotationMatrix3D {
    /*!
     * \brief default constructor
     * \param[in] v1: first material axis
     * \param[in] s1: storage mode used for the first material axis
     * \param[in] v2: second material axis
     * \param[in] s1: storage mode used for the second material axis
     */
    RotationMatrix3D(const std::span<const mgis::real> &,
                     const mgis::StorageMode &,
                     const std::span<const mgis::real> &,
                     const mgis::StorageMode &);
    /*!
     * \brief default constructor
     * \param[in] v1: first material axis
     * \param[in] v2: second material axis
     * \param[in] s: storage mode used for the second material axes
     */
    RotationMatrix3D(const std::span<const mgis::real> &,
                     const std::span<const mgis::real> &,
                     const mgis::StorageMode &);
    //! \brief first material axis
    const MaterialAxisStorage a1;
    //! \brief second material axis
    const MaterialAxisStorage a2;
    //! \brief destructor
    ~RotationMatrix3D();
  };  // end of struct RotationMatrix2D

  /*!
   * \brief an helper function to build a 2D rotation matrix for an in-plane
   * unit vector.
   * \return the matrix whose columns are the material axes, stored row by
   * row, as the matrix of the `@RotationMatrix` keyword of `MTest`
   * \param[in] a: material axis
   */
  std::array<mgis::real, 9u> buildRotationMatrix(
      const std::span<const mgis::real, 2u> &);
  /*!
   * \brief an helper function to build a 3D rotation matrix from the first
   * two material axes.
   * \return the matrix whose columns are the material axes, stored row by
   * row, as the matrix of the `@RotationMatrix` keyword of `MTest`
   * \param[in] a1: first material axis
   * \param[in] a2: second material axis
   */
  std::array<mgis::real, 9u> buildRotationMatrix(
      const std::span<const mgis::real, 3u> &,
      const std::span<const mgis::real, 3u> &);

}  // end of namespace mgis::behaviour

#include "MGIS/Behaviour/RotationMatrix.ixx"

#endif /* LIB_MGIS_BEHAVIOUR_ROTATIONMATRIX_HXX */
