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
#ifndef RBD_LINALG_HPP
#define RBD_LINALG_HPP

#include <iostream>
#include <string>

#include <Eigen/Dense>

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
// tol is relative to the size of the entries / eigenvalues of A
bool isSymmetric(const Matrix &A, double tol = 1e-12);
bool isPositiveDefinite(const Matrix &A, double tol = 1e-12);
bool isSPD(const Matrix &A, double tol = 1e-12);

//=========================================================
// Construction helpers
//=========================================================
// Errors (wrong sizes, singular matrix) are thrown as exceptions
Matrix Skew(const Vector &v);
Vector Axial(const Matrix &S);   // Inverse of Skew: Axial(Skew(v)) = v
Matrix Inverse(const Matrix &A);

// The rotation closest to A (in the Frobenius norm): the orthogonal
// factor of the polar decomposition, U V^T with A = U S V^T (SVD).
// Throws if that is a reflection (det < 0) instead of a rotation.
Matrix NearestRotation(const Matrix &A);

// Moment of force f acting at arm r, defined as the dual of Skew:
//    Moment(r, f) . w  ==  f . (Skew(w) r)    for all w
// so that it is energy consistent with the rotation update.
// This is the usual r x f (in 2D its z-component).
Vector Moment(const Vector &r, const Vector &f);

// Rotation vector (axis * angle) of the rotation matrix R, in the
// same convention as Skew, i.e. R = exp(Skew(RotationVector(R))).
// 2D: 1 component, 3D: 3 components. The angle is in [0, pi]
// (3D) or (-pi, pi] (2D), so it jumps when passing half a turn.
Vector RotationVector(const Matrix &R);

//=========================================================
// Print routines
//=========================================================
void PrintVector(std::ostream &out, const Vector &v, const std::string &key = "");
void PrintMatrix(std::ostream &out, const Matrix &m, const std::string &key = "");

#endif
