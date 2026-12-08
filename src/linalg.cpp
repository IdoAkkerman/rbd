/*
* RBD: rigid body dynamics adapter for preCICE
* Copyright (C) 2025  I.Akkerman@tudelft.nl
*
* This program is free software: you can redistribute it and/or modify
* it under the terms of the GNU General Public License as published by
* the Free Software Foundation, either version 3 of the License, or
* (at your option) any later version.
*
* This program is distributed in the hope that it will be useful,
* but WITHOUT ANY WARRANTY; without even the implied warranty of
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
* GNU General Public License for more details.
*
* You should have received a copy of the GNU General Public License
* along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/
#include <cmath>
#include <stdexcept>
#include <string>

#include "linalg.hpp"

namespace rbd
{

//=========================================================
// Matrix properties
//=========================================================
// Tolerances are relative to the largest entry of A, so the checks
// do not depend on the units (scale) of A.
bool IsSymmetric(const Matrix &A, double tol)
{
   if (A.rows() != A.cols()) { return false; }
   if (A.size() == 0) { return true; }
   const double scale = A.cwiseAbs().maxCoeff();
   return (A - A.transpose()).cwiseAbs().maxCoeff() <= tol*scale;
}

// x^T A x > 0 for all x  <=>  the symmetric part of A has
// only positive eigenvalues
bool IsPositiveDefinite(const Matrix &A, double tol)
{
   if (A.rows() != A.cols() || A.size() == 0) { return false; }
   Matrix S = 0.5*(A + A.transpose());
   Eigen::SelfAdjointEigenSolver<Matrix> es(S, Eigen::EigenvaluesOnly);
   const double scale = es.eigenvalues().cwiseAbs().maxCoeff();
   return es.eigenvalues().minCoeff() > tol*scale;
}

bool IsSPD(const Matrix &A, double tol)
{
   return IsSymmetric(A, tol) && IsPositiveDefinite(A, tol);
}

//=========================================================
// Generate the skew matrix from a vector, such that
// Skew(w)*a = w x a (positive rotation is counter-clockwise)
//   2D: w (1 component, about z) -> 2x2
//   3D: w (3 components)         -> 3x3
//=========================================================
Matrix Skew(const Vector &v)
{
   Matrix sk;

   if (v.size() == 1)
   {
      sk.setZero(2, 2);
      sk(0,1) = -v[0];
      sk(1,0) =  v[0];
   }
   else if (v.size() == 3)
   {
      sk.setZero(3, 3);
      sk(0,1) = -v[2];
      sk(0,2) =  v[1];

      sk(1,0) =  v[2];
      sk(1,2) = -v[0];

      sk(2,0) = -v[1];
      sk(2,1) =  v[0];
   }
   else
   {
      throw std::invalid_argument("Skew: vector of size " + std::to_string(v.size()));
   }

   return sk;
}

//=========================================================
// Axial vector of a skew matrix (inverse of Skew)
//=========================================================
Vector Axial(const Matrix &S)
{
   Vector v;
   if (S.rows() == 2 && S.cols() == 2)
   {
      v.resize(1);
      v[0] = 0.5*(S(1,0) - S(0,1));
   }
   else if (S.rows() == 3 && S.cols() == 3)
   {
      v.resize(3);
      v[0] = 0.5*(S(2,1) - S(1,2));
      v[1] = 0.5*(S(0,2) - S(2,0));
      v[2] = 0.5*(S(1,0) - S(0,1));
   }
   else
   {
      throw std::invalid_argument("Axial: matrix of size " + std::to_string(S.rows()));
   }
   return v;
}

//=========================================================
// Moment of a force: r x f
//=========================================================
Vector Moment(const Vector &r, const Vector &f)
{
   if (r.size() != f.size())
   {
      throw std::invalid_argument("Moment: arm and force differ in size");
   }
   Vector M;
   if (r.size() == 2)
   {
      // r and f in the xy-plane: r x f = (0, 0, r_x f_y - r_y f_x)
      M.resize(1);
      M[0] = r[0]*f[1] - r[1]*f[0];
   }
   else if (r.size() == 3)
   {
      M = Eigen::Vector3d(r).cross(Eigen::Vector3d(f));
   }
   else
   {
      throw std::invalid_argument("Moment: vectors of size " + std::to_string(r.size()));
   }
   return M;
}

//=========================================================
// Rotation vector of a rotation matrix
//=========================================================
Vector RotationVector(const Matrix &R)
{
   Vector rv;
   if (R.rows() == 2)
   {
      // R = [c -s; s c]
      rv.resize(1);
      rv[0] = std::atan2(R(1,0), R(0,0));
   }
   else if (R.rows() == 3)
   {
      Eigen::AngleAxisd aa{Eigen::Matrix3d(R)};
      rv = aa.angle()*aa.axis();
   }
   else
   {
      throw std::invalid_argument("RotationVector: matrix of size " + std::to_string(R.rows()));
   }
   return rv;
}

//=========================================================
// Matrix inverse (LU with full pivoting)
//=========================================================
Matrix Inverse(const Matrix &A)
{
   Eigen::FullPivLU<Matrix> lu(A);
   if (!lu.isInvertible())
   {
      throw std::runtime_error("Inverse: matrix is singular");
   }
   return lu.inverse();
}

//=========================================================
// Nearest rotation: orthogonal polar factor via the SVD
//=========================================================
Matrix NearestRotation(const Matrix &A)
{
   Eigen::JacobiSVD<Matrix> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
   Matrix Q = svd.matrixU()*svd.matrixV().transpose();
   if (!(Q.determinant() > 0))
   {
      throw std::invalid_argument("NearestRotation: matrix is a reflection, not a rotation");
   }
   return Q;
}

//=========================================================
// Vector print routine:  key = [a, b, c]
//=========================================================
void PrintVector(std::ostream &out, const Vector &v, const std::string &key)
{
   if (!key.empty()) { out<<key<<" = "; }
   out<<"[";
   for (Eigen::Index i = 0; i < v.size(); i++)
   {
      if (i != 0) { out<<", "; }
      out<<v[i];
   }
   out<<"]\n";
}

//=========================================================
// Matrix print routine, one row per line:
//   key = [a, b]
//         [c, d]
//=========================================================
void PrintMatrix(std::ostream &out, const Matrix &m, const std::string &key)
{
   std::string indent;
   if (key.empty())
   {
      out<<"\n";
   }
   else
   {
      out<<key<<" = ";
      indent.assign(3 + key.length(), ' ');
   }

   for (Eigen::Index i = 0; i < m.rows(); i++)
   {
      if (i != 0) { out<<indent; }
      PrintVector(out, m.row(i).transpose());
   }
}

} // namespace rbd
