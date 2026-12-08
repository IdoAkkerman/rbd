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
#ifndef RBD_LINALG_HPP
#define RBD_LINALG_HPP

#include <iostream>
#include <string>

#include <Eigen/Dense>

namespace rbd
{

//=========================================================
// Dense linear algebra types (thin aliases around Eigen)
//
// Sizes are only known at run time (2D or 3D), hence the
// dynamic types. Matrices are stored row-major so that
// data() matches the row-by-row layout used in the json
// input files and in the data exchanged with preCICE.
//=========================================================
using Vector = Eigen::VectorXd;
using Matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic,
                             Eigen::RowMajor>;

//=========================================================
// Matrix properties
//=========================================================
// The tolerance tol is relative to the size of the entries (symmetry)
// or of the eigenvalues (positive definiteness) of A, so the checks do
// not depend on units.
bool IsSymmetric(const Matrix &A, double tol = 1e-12);
bool IsPositiveDefinite(const Matrix &A, double tol = 1e-12);
bool IsSPD(const Matrix &A, double tol = 1e-12);   // symmetric positive definite

//=========================================================
// Matrix operations (errors such as wrong sizes or a singular
// matrix are thrown as exceptions)
//=========================================================
Matrix Inverse(const Matrix &A);

// The rotation closest to A (in the Frobenius norm): the orthogonal
// factor of the polar decomposition, U V^T with A = U S V^T (SVD).
// Throws if that is a reflection (det < 0) instead of a rotation.
Matrix NearestRotation(const Matrix &A);

//=========================================================
// Rotations
//
// An angular velocity w (2D: 1 component about z, 3D: 3) is turned
// into the matrix Skew(w), with Skew(w) a = w x a: the velocity of a
// point at a when rotating with w. Positive rotation is
// counter-clockwise (right-hand rule).
//=========================================================
Matrix Skew(const Vector &v);
Vector Axial(const Matrix &S);   // Inverse of Skew: Axial(Skew(v)) = v

// Moment of a force f acting at arm r: the cross product r x f.
// In 2D, think of r and f as 3D vectors in the xy-plane (z = 0): then
// r x f points in the z-direction, and the 2D moment is its
// z-component r_x f_y - r_y f_x (positive counter-clockwise).
Vector Moment(const Vector &r, const Vector &f);

// Rotation vector of the rotation matrix R: the axis of rotation times
// the angle (radians). It is the inverse of Rodrigues' formula,
// R = exp(Skew(RotationVector(R))) with exp the matrix exponential.
// 2D: 1 component, 3D: 3 components. The angle is in [0, pi] (3D) or
// (-pi, pi] (2D), so it jumps when the body passes half a turn.
Vector RotationVector(const Matrix &R);

//=========================================================
// Print routines
//=========================================================
void PrintVector(std::ostream &out, const Vector &v, const std::string &key = "");
void PrintMatrix(std::ostream &out, const Matrix &m, const std::string &key = "");

} // namespace rbd

#endif
