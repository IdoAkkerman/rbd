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

//=========================================================
// Tests against exact (analytical) solutions
//=========================================================
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "rigid-body.hpp"

namespace
{

int failures = 0;

void Check(const std::string &name, bool ok, double value, double target)
{
   std::printf("%-4s %-55s value = % .10e  (target % .10e)\n",
               ok ? "PASS" : "FAIL", name.c_str(), value, target);
   if (!ok) { failures++; }
}

void CheckClose(const std::string &name, double value, double target, double tol)
{
   Check(name, std::fabs(value - target) <= tol, value, target);
}

// Integrate with constant loads and a fixed time step up to t_end
void Run(RigidBody &rb, const Vector &F, const Vector &M, double dt, double t_end)
{
   const int n = static_cast<int>(std::lround(t_end/dt));
   for (int i = 0; i < n; i++)
   {
      rb.ComputeMotion(dt, F, M);
      rb.EndTimeStep();
   }
}

Json Body(int dim)
{
   Json j;
   j["dimension"] = dim;
   j["mass"] = 2.0;
   j["I0"] = (dim == 2) ? Matrix::Identity(1, 1) : Matrix(Matrix::Identity(3, 3));
   return j;
}

//---------------------------------------------------------
// Free mass under a constant force: v = F t/m, x = F t^2/(2m).
// Crank-Nicolson integrates this exactly, for any time step.
//---------------------------------------------------------
void FreeMass(int dim)
{
   for (double dt: {0.25, 0.1, 0.01})
   {
      RigidBody rb(Body(dim));
      Vector F = Vector::LinSpaced(dim, 1, dim);
      Run(rb, F, Vector::Zero(rb.GetRDimension()), dt, 1.0);

      const State &s = rb.GetOldState();
      const std::string tag = std::to_string(dim) + "D free mass, dt = " + std::to_string(dt);
      CheckClose(tag + ": |v - F t/m|",       (s.v - F/2.0).norm(), 0.0, 1e-12);
      CheckClose(tag + ": |x - F t^2/(2m)|",  (s.x - F/4.0).norm(), 0.0, 1e-12);
   }
}

//---------------------------------------------------------
// Damped spring-mass system  m x'' + c x' + k x = F, from rest.
// Checks the error and second order convergence.
//---------------------------------------------------------
double SpringMassError(double dt)
{
   const double m = 1.0, c = 0.4, k = 4.0, F0 = 1.0, T = 2.0;

   Json j = Body(2);
   j["mass"] = m;
   j["Ct"] = Matrix(c*Matrix::Identity(2, 2));
   j["Kt"] = Matrix(k*Matrix::Identity(2, 2));
   RigidBody rb(j);
   Vector F(2); F << F0, -F0;
   Run(rb, F, Vector::Zero(1), dt, T);

   const double w0 = std::sqrt(k/m), zeta = c/(2*std::sqrt(k*m));
   const double wd = w0*std::sqrt(1 - zeta*zeta);
   const double x  = F0/k*(1 - std::exp(-zeta*w0*T)*(std::cos(wd*T) +
                                         zeta*w0/wd*std::sin(wd*T)));
   Vector x_exact(2); x_exact << x, -x;
   return (rb.GetOldState().x - x_exact).norm();
}

void SpringMass()
{
   const double e1 = SpringMassError(0.02);
   const double e2 = SpringMassError(0.01);
   CheckClose("2D spring-mass-damper, dt = 0.01: |x - x_exact|", e2, 0.0, 1e-4);
   CheckClose("2D spring-mass-damper: convergence order", std::log2(e1/e2), 2.0, 0.1);
}

//---------------------------------------------------------
// Rotation from rest under a constant moment about a principal
// axis: w = M t/I (exact), angle = M t^2/(2I) (2nd order).
// A positive moment gives a counter-clockwise rotation.
//---------------------------------------------------------
void ConstantMoment()
{
   const double t = 1.0, dt = 0.01;

   {  // 2D, I = 1
      RigidBody rb(Body(2));
      Vector M(1); M << 0.5;
      Run(rb, Vector::Zero(2), M, dt, t);
      const State &s = rb.GetOldState();
      CheckClose("2D constant moment: w = M t/I",            s.w[0], 0.5, 1e-12);
      CheckClose("2D constant moment: angle = M t^2/(2I)",  RotationVector(s.R)[0], 0.25, 1e-5);
      CheckClose("2D constant moment: R(1,0) = sin(angle)",  s.R(1,0), std::sin(0.25), 1e-5);
      CheckClose("2D constant moment: theta = angle",        s.theta[0], 0.25, 1e-5);
   }
   {  // 3D, I0 = diag(1,2,3), moment about z
      Json j = Body(3);
      j["I0"] = Matrix(Eigen::Vector3d(1, 2, 3).asDiagonal());
      RigidBody rb(j);
      Vector M(3); M << 0, 0, 1.5;
      Run(rb, Vector::Zero(3), M, dt, t);
      const State &s = rb.GetOldState();
      Vector w_exact(3);  w_exact  << 0, 0, 0.5;
      Vector rv_exact(3); rv_exact << 0, 0, 0.25;
      CheckClose("3D constant moment: |w - M t/I|",           (s.w - w_exact).norm(), 0.0, 1e-12);
      CheckClose("3D constant moment: |angle - M t^2/(2I)|",  (RotationVector(s.R) - rv_exact).norm(), 0.0, 1e-5);
   }
}

//---------------------------------------------------------
// Rotational spring: static equilibrium Kr theta = M, reached
// with (near critical) rotational damping.
//---------------------------------------------------------
void RotationalSpring()
{
   {  // 2D
      Json j = Body(2);
      j["Kr"] = Matrix(Matrix::Constant(1, 1, 100.0));
      j["Cr"] = Matrix(Matrix::Constant(1, 1, 20.0));
      RigidBody rb(j);
      Vector M(1); M << 1.0;
      Run(rb, Vector::Zero(2), M, 0.01, 10.0);
      CheckClose("2D rotational spring: angle = M/Kr",
                 RotationVector(rb.GetOldState().R)[0], 0.01, 1e-8);
   }
   {  // 3D, anisotropic
      Json j = Body(3);
      j["Kr"] = Matrix(Eigen::Vector3d(100, 200, 300).asDiagonal());
      j["Cr"] = Matrix(Eigen::Vector3d(20, 28, 35).asDiagonal());
      RigidBody rb(j);
      Vector M(3); M << 0.5, 1.0, 1.5;
      Run(rb, Vector::Zero(3), M, 0.01, 10.0);
      Vector rv_exact = Vector::Constant(3, 0.005);
      CheckClose("3D rotational spring: |theta - Kr^-1 M|",
                 (RotationVector(rb.GetOldState().R) - rv_exact).norm(), 0.0, 1e-8);
   }
}

//---------------------------------------------------------
// Torque free asymmetric body, spinning close to its unstable
// middle axis: angular momentum is conserved exactly, energy
// approximately, R stays orthogonal.
//---------------------------------------------------------
void TorqueFree()
{
   Json j = Body(3);
   j["I0"] = Matrix(Eigen::Vector3d(1, 2, 3).asDiagonal());
   j["initial_condition"] = {{"w", {0.1, 2.0, 0.1}}};
   RigidBody rb(j);

   const State &s = rb.GetOldState();
   const Vector L0 = s.I*s.w;
   const double E0 = 0.5*s.w.dot(s.I*s.w);
   Run(rb, Vector::Zero(3), Vector::Zero(3), 0.01, 20.0);

   const Vector L = s.I*s.w;
   const double E = 0.5*s.w.dot(s.I*s.w);
   CheckClose("3D torque free: |L - L0|/|L0|", (L - L0).norm()/L0.norm(), 0.0, 1e-12);
   CheckClose("3D torque free: |E - E0|/E0",   std::fabs(E - E0)/E0,      0.0, 1e-5);
   CheckClose("3D torque free: |R R^T - 1|",
              (s.R*s.R.transpose() - Matrix::Identity(3, 3)).norm(), 0.0, 1e-12);
}

//---------------------------------------------------------
// Input angles: round trip angles -> R -> angles
//---------------------------------------------------------
void InputAngles()
{
   for (double a: {0.3, 2.0, -2.5})
   {
      State s(2);
      s.Read(Json{{"radians", {a}}});
      const std::string tag = "2D radians " + std::to_string(a);
      CheckClose(tag + ": R(1,0) = sin(a)",        s.R(1,0), std::sin(a), 1e-14);
      CheckClose(tag + ": GetRotation(R) = a",     GetRotation(s.R)[0], a, 1e-14);
      CheckClose(tag + ": RotationVector(R) = a",  RotationVector(s.R)[0], a, 1e-14);
   }
   {
      State s(3);
      s.Read(Json{{"radians", {1.2, 0.1, -0.4}}});
      Vector a(3); a << 1.2, 0.1, -0.4;
      CheckClose("3D radians: |GetRotation(R) - a|", (GetRotation(s.R) - a).norm(), 0.0, 1e-14);
   }
   {
      State s(3);
      s.Read(Json{{"angles_deg", {60, 10, 10}}});
      Vector a(3); a << 60, 10, 10;
      a *= M_PI/180;
      CheckClose("3D angles_deg: |GetRotation(R) - a|", (GetRotation(s.R) - a).norm(), 0.0, 1e-14);
   }
   {
      State s(2);
      s.Read(Json::object());
      Check("2D no rotation given: theta has 1 component", s.theta.size() == 1, s.theta.size(), 1);
   }
}

//---------------------------------------------------------
// Conventions: Skew(w) a = w x a, Moment = r x f, and Moment is
// the dual of Skew: Moment(r,f).w = f.(Skew(w) r)
//---------------------------------------------------------
void Conventions()
{
   {
      Vector r(2), f(2), w(1);
      r << 1, 0; f << 0, 1; w << 1;
      CheckClose("2D Moment((1,0), (0,1)) = +1",          Moment(r, f)[0], 1.0, 0);
      CheckClose("2D Skew(1)*(1,0) = (0,1): y-component", (Skew(w)*r)[1], 1.0, 0);
   }
   for (int dim: {2, 3})
   {
      const int rdim = (dim == 2) ? 1 : 3;
      Vector r = Vector::LinSpaced(dim, 0.3, 1.7);
      Vector f = Vector::LinSpaced(dim, -2.0, 0.5);
      Vector w = Vector::LinSpaced(rdim, 0.7, -1.1);
      CheckClose(std::to_string(dim) + "D Moment(r,f).w - f.(Skew(w) r)",
                 Moment(r, f).dot(w) - f.dot(Skew(w)*r), 0.0, 1e-14);
   }
   {
      Eigen::Vector3d axis(1, -2, 0.5);
      axis.normalize();
      Matrix R = Eigen::AngleAxisd(0.7, axis).toRotationMatrix();
      CheckClose("3D RotationVector(exp(0.7 n)) = 0.7 n",
                 (RotationVector(R) - Vector(0.7*axis)).norm(), 0.0, 1e-14);
   }
}

//---------------------------------------------------------
// Time dependent load, averaged over the step (trapezoidal):
// free mass with F = F0 t gives v = F0 t^2/(2m) exactly and
// x = F0 t^3/(6m) to second order. Same for a moment M = M0 t.
//---------------------------------------------------------
void LinearLoad()
{
   auto run = [](double dt, double &v, double &x, double &w)
   {
      RigidBody rb(Body(2));                       // m = 2, I = 1
      Vector F0(2); F0 << 1, 0;
      Vector M0(1); M0 << 1;
      const int n = static_cast<int>(std::lround(1.0/dt));
      for (int i = 0; i < n; i++)
      {
         const double t0 = i*dt, t1 = (i + 1)*dt;
         rb.ComputeMotion(dt, Load(t0*F0, t0*M0), Load(t1*F0, t1*M0));
         rb.EndTimeStep();
      }
      v = rb.GetOldState().v[0];
      x = rb.GetOldState().x[0];
      w = rb.GetOldState().w[0];
   };

   double v1, x1, w1, v2, x2, w2;
   run(0.1,  v1, x1, w1);
   run(0.05, v2, x2, w2);
   CheckClose("linear force: v = F0 t^2/(2m)",          v2, 0.25, 1e-14);
   CheckClose("linear moment: w = M0 t^2/(2I)",         w2, 0.5,  1e-14);
   CheckClose("linear force: x convergence order",
              std::log2(std::fabs(x1 - 1.0/12)/std::fabs(x2 - 1.0/12)), 2.0, 0.05);
}

//---------------------------------------------------------
// Moment of forces with an arm, evaluated in the rotated
// configuration: Load::Moment(R) = M + sum_i (R X_i) x f_i
//---------------------------------------------------------
void LoadMoment()
{
   Eigen::Vector3d axis(0.3, -1, 2);
   axis.normalize();
   const Matrix R = Eigen::AngleAxisd(1.1, axis).toRotationMatrix();

   Matrix X(3, 3), f(3, 3);                     // one vertex per row
   X << 1, 0, 0,   0, 2, -1,   0.5, 0.5, 3;
   f << 0, 1, 2,   -1, 0, 4,   3, -2, 1;

   Load L(3);
   L.M << 0.1, 0.2, 0.3;
   L.F = f.colwise().sum().transpose();
   L.B = f.transpose()*X;

   Vector M = L.M;
   for (int i = 0; i < 3; i++)
   {
      M += Moment(R*X.row(i).transpose(), f.row(i).transpose());
   }
   CheckClose("3D Load::Moment(R) = M + sum (R X_i) x f_i", (L.Moment(R) - M).norm(), 0.0, 1e-13);
}

//---------------------------------------------------------
// Pendulum: a fixed force f = (0, -1) acting at arm X = (1, 0),
// I = 1, so theta'' = -cos(theta). The moment depends on the
// unknown rotation; the scheme should be second order.
// Reference by RK4 with a small time step.
//---------------------------------------------------------
double PendulumReference(double T)
{
   double th = 0, om = 0;
   const double h = 1e-4;
   auto acc = [](double a) { return -std::cos(a); };
   for (int i = 0; i < static_cast<int>(std::lround(T/h)); i++)
   {
      const double k1t = om,              k1o = acc(th);
      const double k2t = om + 0.5*h*k1o,  k2o = acc(th + 0.5*h*k1t);
      const double k3t = om + 0.5*h*k2o,  k3o = acc(th + 0.5*h*k2t);
      const double k4t = om + h*k3o,      k4o = acc(th + h*k3t);
      th += h/6*(k1t + 2*k2t + 2*k3t + k4t);
      om += h/6*(k1o + 2*k2o + 2*k3o + k4o);
   }
   return th;
}

double PendulumError(double dt, double ref)
{
   RigidBody rb(Body(2));
   Load L(2);
   Vector X(2), f(2);
   X << 1, 0;
   f << 0, -1;
   L.B = f*X.transpose();
   const int n = static_cast<int>(std::lround(2.0/dt));
   for (int i = 0; i < n; i++)
   {
      rb.ComputeMotion(dt, L, L);
      rb.EndTimeStep();
   }
   return std::fabs(RotationVector(rb.GetOldState().R)[0] - ref);
}

void Pendulum()
{
   const double ref = PendulumReference(2.0);
   const double e1 = PendulumError(0.02, ref);
   const double e2 = PendulumError(0.01, ref);
   CheckClose("2D pendulum, dt = 0.01: |angle - angle_ref|", e2, 0.0, 1e-4);
   CheckClose("2D pendulum: convergence order", std::log2(e1/e2), 2.0, 0.1);
}

//---------------------------------------------------------
// Body fixed rotational damping (Cr_body) versus global (Cr).
// I0 = 1, body turned 90 degrees about z (body y-axis along
// global -x), spinning about global x without moment. The spin
// axis stays along body y, so w_x = w0 exp(-c t) with c the
// body-y damping for Cr_body, or the global-x damping for Cr.
// Both given: their sum.
//---------------------------------------------------------
double SpinDecay(const Json &damping)
{
   Json j = Body(3);
   j["mass"] = 1.0;
   for (const auto &item: damping.items()) { j[item.key()] = item.value(); }
   j["initial_condition"] = {{"w", {2.0, 0.0, 0.0}}, {"radians", {0.0, 0.0, M_PI/2}}};
   RigidBody rb(j);
   Run(rb, Vector::Zero(3), Vector::Zero(3), 0.01, 1.0);
   const Vector &w = rb.GetOldState().w;
   if (w.tail(2).norm() > 1e-12) { return -1; }   // spin axis must not change
   return w[0];
}

void BodyDamping()
{
   const Json diag = Matrix(Eigen::Vector3d(1, 3, 5).asDiagonal());
   const Json half = Matrix(Eigen::Vector3d(0.5, 0, 0).asDiagonal());

   // Crank-Nicolson solution of w' = -c w (100 steps of 0.01), which
   // is the exponential w0 exp(-c t) up to O(dt^2)
   auto cn = [](double c) { const double a = 0.01*c;
                            return 2*std::pow((1 - a/2)/(1 + a/2), 100); };

   CheckClose("3D Cr_body: w = w0 exp(-c_body_y t)  (discrete)",
              SpinDecay({{"Cr_body", diag}}), cn(3.0), 1e-12);
   CheckClose("3D Cr (global): w = w0 exp(-c_global_x t)  (discrete)",
              SpinDecay({{"Cr", diag}}), cn(1.0), 1e-12);
   CheckClose("3D Cr + Cr_body: damping adds up  (discrete)",
              SpinDecay({{"Cr", half}, {"Cr_body", diag}}), cn(3.5), 1e-12);
   CheckClose("3D Cr_body: close to w0 exp(-c_body_y t)",
              SpinDecay({{"Cr_body", diag}}), 2*std::exp(-3.0), 1e-4);

   // 2D: rotation about the fixed z-axis, both are the same
   auto spin2D = [](const char *key)
   {
      Json j = Body(2);
      j[key] = Matrix(Matrix::Constant(1, 1, 2.0));
      j["initial_condition"] = {{"w", {1.0}}};
      RigidBody rb(j);
      Run(rb, Vector::Zero(2), Vector::Zero(1), 0.01, 1.0);
      return rb.GetOldState().w[0];
   };
   CheckClose("2D Cr_body = Cr", spin2D("Cr_body") - spin2D("Cr"), 0.0, 0.0);
}

//---------------------------------------------------------
// Body fixed rotational stiffness (Kr_body) versus global (Kr).
// Static equilibrium under a moment M that is not along a
// principal axis, reached with damping:
//   global:      Kr theta = M                 (linear)
//   body fixed:  R Kr_body R^T theta = M      (nonlinear)
//   both:        (Kr + R Kr_body R^T) theta = M
// with theta the rotation vector of R.
//---------------------------------------------------------
Vector SpringEquilibrium(const Json &stiffness)
{
   Json j = Body(3);
   for (const auto &item: stiffness.items()) { j[item.key()] = item.value(); }
   j["Cr"] = Matrix(Eigen::Vector3d(20, 28, 35).asDiagonal());
   RigidBody rb(j);
   Vector M(3); M << 10, 20, 30;
   Run(rb, Vector::Zero(3), M, 0.01, 10.0);
   return RotationVector(rb.GetOldState().R);
}

void BodyStiffness()
{
   const Matrix K = Eigen::Vector3d(100, 200, 300).asDiagonal();
   const Matrix half = 0.5*K;
   Vector M(3); M << 10, 20, 30;
   auto rot = [](const Vector &th)
   {
      return Matrix(Eigen::AngleAxisd(th.norm(), Eigen::Vector3d(th.normalized())).toRotationMatrix());
   };

   const Vector th_global = SpringEquilibrium({{"Kr", K}});
   CheckClose("3D Kr (global): |Kr theta - M|", (K*th_global - M).norm(), 0.0, 1e-8);

   const Vector th_body = SpringEquilibrium({{"Kr_body", K}});
   const Matrix R = rot(th_body);
   CheckClose("3D Kr_body: |R Kr_body R^T theta - M|",
              (R*K*R.transpose()*th_body - M).norm(), 0.0, 1e-8);
   Check("3D Kr_body: differs from global answer",
         (th_body - th_global).norm() > 1e-3, (th_body - th_global).norm(), 1e-3);

   const Vector th_both = SpringEquilibrium({{"Kr", half}, {"Kr_body", half}});
   const Matrix Rb = rot(th_both);
   CheckClose("3D Kr + Kr_body: |(Kr + R Kr_body R^T) theta - M|",
              ((half + Rb*half*Rb.transpose())*th_both - M).norm(), 0.0, 1e-8);

   // 2D: rotation about the fixed z-axis, both are the same
   auto spring2D = [](const char *key)
   {
      Json j = Body(2);
      j[key] = Matrix(Matrix::Constant(1, 1, 100.0));
      j["Cr"] = Matrix(Matrix::Constant(1, 1, 20.0));
      RigidBody rb(j);
      Run(rb, Vector::Zero(2), Vector::Constant(1, 1.0), 0.01, 2.0);
      return RotationVector(rb.GetOldState().R)[0];
   };
   CheckClose("2D Kr_body = Kr", spring2D("Kr_body") - spring2D("Kr"), 0.0, 0.0);
}

//---------------------------------------------------------
// Rotation iteration: converges well within the default number
// of iterations, and reports failure when it cannot converge
//---------------------------------------------------------
void Convergence()
{
   Json j = Body(3);
   j["I0"] = Matrix(Eigen::Vector3d(1, 2, 3).asDiagonal());
   j["initial_condition"] = {{"w", {0.1, 2.0, 0.1}}};

   RigidBody rb(j);
   const bool ok = rb.ComputeMotion(0.05, Vector::Zero(3), Vector::Zero(3));
   Check("3D rotation iteration converges", ok && rb.GetIterationCount() < 20,
         rb.GetIterationCount(), 20);

   RigidBody rb1(j);
   const bool ok1 = rb1.ComputeMotion(0.05, Vector::Zero(3), Vector::Zero(3), 1);
   Check("3D rotation iteration, iter_max = 1: reports failure", !ok1, ok1, 0);
}

}

int main()
{
   FreeMass(2);
   FreeMass(3);
   SpringMass();
   ConstantMoment();
   RotationalSpring();
   TorqueFree();
   InputAngles();
   Conventions();
   LinearLoad();
   LoadMoment();
   Pendulum();
   Convergence();
   BodyDamping();
   BodyStiffness();

   std::printf("\n%d failure(s)\n", failures);
   return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
