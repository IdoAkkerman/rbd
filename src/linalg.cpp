/*
* RBD Rigid body dynamics adaptor for precice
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
#include <cassert>
#include <cmath>
#include <cstdlib>

#include "linalg.hpp"

//=========================================================
// Matrix properties
//=========================================================
bool isSymmetric(const Matrix &A, double tol)
{
   return (A.rows() == A.cols()) &&
          ((A - A.transpose()).cwiseAbs().maxCoeff() <= tol);
}

// x^T A x > 0 for all x  <=>  the symmetric part of A has
// only positive eigenvalues
bool isPositiveDefinite(const Matrix &A, double tol)
{
   assert(A.rows() == A.cols());
   Matrix S = 0.5*(A + A.transpose());
   Eigen::SelfAdjointEigenSolver<Matrix> es(S, Eigen::EigenvaluesOnly);
   return es.eigenvalues().minCoeff() > tol;
}

bool isSPD(const Matrix &A, double tol)
{
   return isSymmetric(A, tol) && isPositiveDefinite(A, tol);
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
      std::cerr<<"Skew: v.size() = "<<v.size()<<std::endl;
      std::abort();
   }

   return sk;
}

//=========================================================
// Moment: dual of Skew
//=========================================================
Vector Moment(const Vector &r, const Vector &f)
{
   assert(r.size() == f.size());
   Vector M;
   if (r.size() == 2)
   {
      // f . (Skew(w) r) = w (r_x f_y - r_y f_x), i.e. (r x f)_z
      M.resize(1);
      M[0] = r[0]*f[1] - r[1]*f[0];
   }
   else if (r.size() == 3)
   {
      M = Eigen::Vector3d(r).cross(Eigen::Vector3d(f));
   }
   else
   {
      std::cerr<<"Moment: r.size() = "<<r.size()<<std::endl;
      std::abort();
   }
   return M;
}

//=========================================================
// Rotation vector of a rotation matrix
//=========================================================
Vector RotationVector(const Matrix &R)
{
   Vector theta;
   if (R.rows() == 2)
   {
      // R = [c -s; s c]
      theta.resize(1);
      theta[0] = std::atan2(R(1,0), R(0,0));
   }
   else if (R.rows() == 3)
   {
      Eigen::AngleAxisd aa{Eigen::Matrix3d(R)};
      theta = aa.angle()*aa.axis();
   }
   else
   {
      std::cerr<<"RotationVector: R.rows() = "<<R.rows()<<std::endl;
      std::abort();
   }
   return theta;
}

//=========================================================
// Matrix inverse (LU with full pivoting)
//=========================================================
Matrix Inverse(const Matrix &A)
{
   Eigen::FullPivLU<Matrix> lu(A);
   if (!lu.isInvertible())
   {
      std::cerr<<"Inverse: matrix is singular"<<std::endl;
      std::abort();
   }
   return lu.inverse();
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
