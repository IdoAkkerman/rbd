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

//#include <iostream>

#include <boost/numeric/ublas/vector2.hpp>
#include <boost/numeric/ublas/matrix.hpp> 
#include <boost/numeric/ublas/lu.hpp>
using namespace boost::numeric::ublas;

using Matrix = matrix<double>;
using Vector = vector<double>;

#include <boost/json.hpp>
using JsonValue = boost::json::value;

//=========================================================
// Resize
//=========================================================
void Resize(int dim, Vector&v);
void Resize(int dim, Matrix&m);
void Identity(int dim, Matrix& m);

//=========================================================
//
//=========================================================
double determinant(const Matrix &A);
double trace(const Matrix &A);

bool isSymmetric(const Matrix&A, double tol = 1e-12);
bool isDiagionallyDominant(const Matrix&A);
bool isInvertible(const Matrix&A, double tol = 1e-12);
bool isPositiveDefinite(const Matrix&A, double tol = 1e-12);
bool isSPD(const Matrix&A, double tol = 1e-12);

double Norm(const Vector &v);
double FNorm(const Matrix &m);

//=========================================================
//
//=========================================================
Matrix operator*(const Matrix &A, const Matrix &B);
Vector operator*(const Matrix &A, const Vector &b);

Matrix Skew(const Vector &v);
void SetBlock(Matrix&A, int ii, int jj, const Matrix&B);
Matrix Inverse (const Matrix& input);

//=========================================================
// Print routine
//=========================================================
void PrintVector(std::ostream &out, const Vector &v, const std::string key = "");
void PrintMatrix(std::ostream &out, const Matrix &m, const std::string key = "");

//=========================================================
// Conversion routines
//=========================================================
std::vector<double> to_std(const Vector &v);
std::vector<double> to_std(const Matrix &m);

Vector to_Vector(std::vector<double> &v);
Vector to_Vector(const Matrix &m);
Vector to_Vector(const JsonValue& jv);
Vector to_Vector(const JsonValue& jv, const char *key);

Matrix to_Matrix(std::vector<double> &v);
Matrix to_Matrix(const Vector &v);
Matrix to_Matrix(const JsonValue& jv);
Matrix to_Matrix(const JsonValue& jv, const char *key);

JsonValue to_json(const Vector &v);
JsonValue to_json(const Matrix &m);

void ReadJson(const JsonValue& jv, const char *key, Vector &v);
void ReadJson(const JsonValue& jv, const char *key, Matrix &m);

#endif
