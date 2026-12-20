//===----------------------------------------------------------------------===//
//
//                                   xara
//                             https://xara.dev
//
//----------------------------------------------------------------------------//
//
//
// [1] Perez, C.M., and Filippou F.C. "On Nonlinear Geometric Transformations
//     of Finite Elements" Int. J. Numer. Meth. Engrg. 2024; 
//     https://doi.org/10.1002/nme.7506
//
//===----------------------------------------------------------------------===//

#include <Vector.h>
#include <Matrix.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <BasicFrameTransf.h>
#include "FrameTransform.h"
#include <utility/Unroll.h>
#include <memory>

namespace OpenSees {

namespace {
  template<int ndf>
  const Vector&
  ShapeBasic(const VectorND<2*ndf>& ul)
  {
    static VectorND<6+(ndf-6)*2> ub;
    static Vector wrapper(&ub[0], 6+(ndf-6)*2);
    ub[0] = ul[1*ndf+0]; // Nj
    ub[1] = ul[0*ndf+5];
    ub[2] = ul[1*ndf+5];
    ub[3] = ul[0*ndf+4];
    ub[4] = ul[1*ndf+4];
    ub[5] = ul[1*ndf+3] - ul[0*ndf+3];
    return wrapper;
  }
} // namespace


template<int ndf>
BasicFrameTransf3d<ndf>::BasicFrameTransf3d(FrameTransform<2,ndf> *t)
: CrdTransf(t->getTag(), 0),
  t(*t),
  linear(t->getTag(), t->getNormalVector(), t->getRigidOffsets())
{

}

template<int ndf>
BasicFrameTransf3d<ndf>::~BasicFrameTransf3d()
{
  delete &t;
}

template<int ndf>
int
BasicFrameTransf3d<ndf>::commitState()
{
  return t.commit();
}

template<int ndf>
int
BasicFrameTransf3d<ndf>::revertToLastCommit()
{
  return t.revertToLastCommit();
}

template<int ndf>
int
BasicFrameTransf3d<ndf>::revertToStart()
{
  return t.revertToStart();
}

template<int ndf>
int
BasicFrameTransf3d<ndf>::update()
{
  return t.update();
}


template<int ndf>
int
BasicFrameTransf3d<ndf>::initialize(Node *i, Node *j)
{
  std::array<Node*, 2> nodes = {i, j};

  int ok = t.initialize(nodes);
  if (ok != 0)
    return ok;

  std::destroy_at(&linear);
  new (&linear) LinearFrameTransf<2, ndf>(t.getTag(), t.getNormalVector(),
                    t.getRigidOffsets());

  return linear.initialize(nodes);
}

template<int ndf>
int
BasicFrameTransf3d<ndf>::getLocalAxes(Vector &XAxis, Vector &YAxis, Vector &ZAxis)
{
  Vector3D x, y, z;
  int s = t.getLocalAxes(x, y, z);
  for (int i=0; i<3; i++) {
    XAxis(i) = x[i];
    YAxis(i) = y[i];
    ZAxis(i) = z[i];
  }
  return s;
}

template<int ndf>
double
BasicFrameTransf3d<ndf>::getInitialLength()
{
  return t.getInitialLength();
}

template<int ndf>
double
BasicFrameTransf3d<ndf>::getDeformedLength()
{
  return t.getDeformedLength();
}


template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getBasicTrialDisp()
{
  static VectorND<6> ub{};
  static Vector wrapper(&ub[0], 6);
  Vector3D wi = t.getNodeRotationLogarithm(0),
           wj = t.getNodeRotationLogarithm(1);
  ub[0] = t.getDeformedLength() - t.getInitialLength();
  ub[1] = wi[2];
  ub[2] = wj[2];
  ub[3] = wi[1];
  ub[4] = wj[1];
  ub[5] = wj[0] - wi[0];
  return wrapper;
}


template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getBasicIncrDeltaDisp()
{
  return ShapeBasic<ndf>(t.getStateVariation());
}

template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getBasicIncrDisp()
{
  static VectorND<6> ub{};
  static Vector wrapper(&ub[0], 6);
  opserr << "Unimplemented method\n";
  return wrapper;
}

template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getBasicTrialVel()
{
  static VectorND<6> ub{};
  static Vector wrapper(&ub[0], 6);
  opserr << "Unimplemented method\n";
  return wrapper;
}


template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getGlobalResistingForce(const Vector &q_pres, const Vector &p0)
{
  // transform resisting forces from the basic system to local coordinates
  
  static constexpr int nwm = ndf - 6; // Number of warping DOFs


  static VectorND<NDF*2> pl{};
  static Vector wrapper(&pl[0], NDF*2); // to return reference
  pl.zero();
  pl[0*NDF+0]  = -q_pres[jnx]; // Ni
  pl[0*NDF+3]  = -q_pres[jmx]; // Ti
  pl[0*NDF+4]  =  q_pres[imy];
  pl[0*NDF+5]  =  q_pres[imz];
  pl[1*NDF+0]  =  q_pres[jnx]; // Nj
  pl[1*NDF+3]  =  q_pres[jmx]; // Tj
  pl[1*NDF+4]  =  q_pres[jmy];
  pl[1*NDF+5]  =  q_pres[jmz];

  if constexpr (nwm > 0) // Warping DOFs
    for (int i=0; i<nwm; i++) {
      // TODO
      pl[0*NDF+6+i] = -q_pres[6+i];
      pl[1*NDF+6+i] =  q_pres[6+i];
    }
  //

  t.push(pl, Transform::Total);

  if (p0.Norm() > 0.0)  {
    // Add the external nodal loads

    VectorND<NDF*2> pf{};
    pf[0*NDF + 0] = p0[0]; // N
    pf[0*NDF + 1] = p0[1]; // Vy(I)
    pf[0*NDF + 2] = p0[3]; // Vz(I)
    pf[1*NDF + 1] = p0[2]; // Vy(J)
    pf[1*NDF + 2] = p0[4]; // Vz(J)
    t.push(pf, Transform::Total&~(Transform::Adjoint|Transform::Logarithm));
    pl += pf;
  }

  return wrapper;
}


template<int ndf>
const Matrix &
BasicFrameTransf3d<ndf>::getGlobalStiffMatrix(const Matrix &kb, const Vector &q_pres)
{
  static constexpr int nwm = ndf - 6; // Number of warping DOFs

  static VectorND<NDF*2> pl{};
  pl.zero();
  pl[0*NDF+4]  =  q_pres[imy];
  pl[0*NDF+5]  =  q_pres[imz];
  pl[1*NDF+0]  =  q_pres[jnx];      // Nj
  pl[1*NDF+3]  =  q_pres[jmx];      // Tj
  pl[1*NDF+4]  =  q_pres[jmy];
  pl[1*NDF+5]  =  q_pres[jmz];
  //
  pl[0*NDF+0]  = -q_pres[jnx];      // Ni
  pl[0*NDF+3]  = -q_pres[jmx];      // Ti

  if constexpr (nwm > 0) // Warping DOFs
    for (int i=0; i<nwm; i++) {
      // TODO
      pl[0*NDF+6+i] = -q_pres[6+i];
      pl[1*NDF+6+i] =  q_pres[6+i];
    }

  //
  static MatrixND<2*NDF,2*NDF> kl;
  static Matrix Wrapper(kl.data(), 2*NDF, 2*NDF);

  for (int j = 0; j < NDF*2; ++j) {
    const int jj = iq[j] >= 0 ? iq[j] : -iq[j];
    for (int i = 0; i < NDF*2; ++i) {
      const int ii = iq[i] >= 0 ? iq[i] : -iq[i];
      if (ii >= NBV || jj >= NBV) {
        kl(i, j) = 0.0;
        continue;
      }
      kl(i, j) = kb(ii, jj);
    }
  }

  Repeat<NDF*2> ([&](auto i_) {
    constexpr static int i = i_.value;
    kl(0*NDF+0, i) = kl(i, 0*NDF+0) =  i==0? kl(NDF+0, NDF+0): (i==3? kl(NDF+0, NDF+3) : -kl( NDF+0, i));
    kl(0*NDF+3, i) = kl(i, 0*NDF+3) =  i==0? kl(NDF+3, NDF+0): (i==3? kl(NDF+3, NDF+3) : -kl( NDF+3, i));
  });

  t.push(kl, pl, Transform::Total);

  return Wrapper;
}


template<int ndf>
const Matrix &
BasicFrameTransf3d<ndf>::getInitialGlobalStiffMatrix(const Matrix &kb)
{

  static VectorND<NDF*2> pl{};

  //
  static MatrixND<2*NDF,2*NDF> kl;
  static Matrix Wrapper(kl.data(), 2*NDF, 2*NDF);

  for (int j = 0; j < NDF*2; ++j) {
    const int jj = iq[j] >= 0 ? iq[j] : -iq[j];
    for (int i = 0; i < NDF*2; ++i) {
      const int ii = iq[i] >= 0 ? iq[i] : -iq[i];
      if (ii >= NBV || jj >= NBV) {
        kl(i, j) = 0.0;
        continue;
      }
      kl(i, j) = kb(ii, jj);
    }
  }

  Repeat<NDF*2> ([&](auto i_) {
    constexpr static int i = i_.value;
    kl(0*NDF+0, i) = kl(i, 0*NDF+0) =  i==0? kl(NDF+0, NDF+0): (i==3? kl(NDF+0, NDF+3) : -kl( NDF+0, i));
    kl(0*NDF+3, i) = kl(i, 0*NDF+3) =  i==0? kl(NDF+3, NDF+0): (i==3? kl(NDF+3, NDF+3) : -kl( NDF+3, i));
  });

  t.push(kl, pl, Transform::Total|Transform::Initial);

  return Wrapper;
}


template<int ndf>
CrdTransf *
BasicFrameTransf3d<ndf>::getCopy3d()
{
  return new BasicFrameTransf3d(t.getCopy());
}


template<int ndf>
const Matrix &
BasicFrameTransf3d<ndf>::getGlobalMatrixFromLocal(const Matrix &M)
{
  //
  // Do diag(R)*M*diag(R)'
  //
  static constexpr VectorND<ndf*2> p0{};
  static MatrixND<ndf*2,ndf*2> Kout{};
  static Matrix wrapper(Kout.data(), ndf*2, ndf*2);
  wrapper = M;

  t.push(Kout, p0, Transform::Initial
                 | Transform::Rotation
                 | Transform::Offset);
  return wrapper;
}


template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getPointGlobalCoordFromLocal(const Vector &xl)
{
  static Vector xg(3);
  return xg;
}


template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getPointGlobalDisplFromBasic(double xi, const Vector &uxb)
{
  static Vector uxg(3);
  return uxg;
}

template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getPointLocalDisplFromBasic(double xi, const Vector &uxb)
{
  static Vector uxl(3);
  return uxl;
}

//
// Sensitivity
//
template<int ndf>
bool
BasicFrameTransf3d<ndf>::isShapeSensitivity()
{
  return t.isShapeSensitivity();
}


template<int ndf>
double
BasicFrameTransf3d<ndf>::getLengthGrad()
{
  return t.getLengthGrad();
}

template<int ndf>
double
BasicFrameTransf3d<ndf>::getd1overLdh()
{
  double L = t.getInitialLength();
  return -getLengthGrad()/(L*L);
}

template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getGlobalResistingForceShapeSensitivity(const Vector &q_pres,
                                                           const Vector &p0,
                                                           int gradNumber)
{
  // return t.getGlobalResistingForceShapeSensitivity(pb, p0, gradNumber);

  static constexpr int nwm = ndf - 6; // Number of warping DOFs

  static constexpr double c = 1.0;

  static VectorND<NDF*2> pl{};
  pl.zero();
  pl[0*NDF+0]  = -q_pres[jnx] + p0[0]*c; // Ni
  pl[0*NDF+1]  =  p0[1]*c;               //
  pl[0*NDF+2]  =  p0[3]*c;               //
  pl[0*NDF+3]  = -q_pres[jmx];           // Ti
  pl[0*NDF+4]  =  q_pres[imy];
  pl[0*NDF+5]  =  q_pres[imz];
  pl[1*NDF+0]  =  q_pres[jnx];           // Nj
  pl[1*NDF+1]  =  p0[2]*c;
  pl[1*NDF+2]  =  p0[4]*c;
  pl[1*NDF+3]  =  q_pres[jmx];           // Tj
  pl[1*NDF+4]  =  q_pres[jmy];
  pl[1*NDF+5]  =  q_pres[jmz];

  if constexpr (nwm > 0) // Warping DOFs
    for (int i=0; i<nwm; i++) {
      // TODO
      pl[0*NDF+6+i] = -q_pres[6+i];
      pl[1*NDF+6+i] =  q_pres[6+i];
    }
  //
  
  static VectorND<2*ndf> dp;
  static Vector wrapper(&dp[0], 2*ndf); // to return reference
  dp.zero();

  t.pushGrad(dp, pl);

  return wrapper;
}


template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getBasicDisplFixedGrad()
{
  static VectorND<2*ndf> du;
  t.pullFixedGrad(du);
  return ShapeBasic<ndf>(du);
}

template<int ndf>
const Vector &
BasicFrameTransf3d<ndf>::getBasicDisplTotalGrad(int gradNumber)
{
  static VectorND<2*ndf> du;
  t.pullTotalGrad(du, gradNumber);
  return ShapeBasic<ndf>(du);
}


template<int ndf>
void
BasicFrameTransf3d<ndf>::Print(OPS_Stream &s, int flag)
{
  t.Print(s, flag);
}

}
