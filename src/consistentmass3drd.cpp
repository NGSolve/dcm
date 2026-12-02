#include <comp.hpp>
#include <functional>
#include <initializer_list>
#include "intrules.hpp"
#include "hcurldualcells.hpp"
#include "hcurlprimalcells.hpp"
#include "consistentmass.hpp"


namespace ngcomp
{

  namespace
  {
    constexpr int NF = 11;       // 3 constants + 8 div-free linear fields

    Mat<3,3> LinMat (int k)
    {
      static const int ij[6][2] = { {0,1}, {0,2}, {1,0}, {1,2}, {2,0}, {2,1} };
      Mat<3,3> L = 0.0;
      if (k < 6) L(ij[k][0], ij[k][1]) = 1;
      else if (k == 6) { L(0,0) = 1; L(1,1) = -1; }
      else { L(1,1) = 1; L(2,2) = -1; }
      return L;
    }

    // field p_k(x) and its potential q_k (curl q = p)
    inline Vec<3> FieldP (int k, Vec<3> x)
    {
      if (k < 3) { Vec<3> e = 0.0; e(k) = 1; return e; }
      return LinMat(k-3) * x;
    }
    inline Vec<3> FieldQ (int k, Vec<3> x)
    {
      if (k < 3) { Vec<3> e = 0.0; e(k) = 1; return 0.5 * Cross (e, x); }
      return (1.0/3) * Cross (Vec<3>(LinMat(k-3) * x), x);
    }

    void Center (Vec<3> x0, FlatMatrix<> A)
    {
      A = 0.0;
      for (int i = 0; i < NF; i++) A(i,i) = 1;
      for (int k = 0; k < 8; k++)
        {
          Vec<3> c = LinMat(k) * x0;
          for (int i = 0; i < 3; i++) A(i, 3+k) = -c(i);
        }
    }

    // M = F F^T with F^-1 = Lambda^-1/2 Q^T from the eigen decomposition (any factor gives the same weighted least norm)
    void InvSqrtFactor (FlatMatrix<> M, FlatMatrix<> Finv, LocalHeap & lh)
    {
      HeapReset hr(lh);
      int n = M.Height();
      FlatMatrix<> a(n, n, lh);
      FlatMatrix<double,ColMajor> Q(n, n, lh);
      FlatVector<> lam(n, lh);
      a = M;
      CalcEigenSymmetric (a, lam, Q);
      if (lam(0) <= 0) throw Exception ("ConsistentMassesMaxwell3DRD: lumped H mass not positive");
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) Finv(i,j) = Q(j,i) / sqrt(lam(i));
    }

    // Paige-Saunders LSQR, stopping rules and recursions as scipy.sparse.linalg.lsqr (damp = 0, conlim = 1e8)
    typedef std::function<void(FlatVector<>, FlatVector<>)> LinOp;

    int Lsqr (size_t m, size_t n, const LinOp & matvec, const LinOp & rmatvec,
              FlatVector<> b, FlatVector<> x, double tol, int iterlim)
    {
      // chunked loops: deterministic partial sums, parallel over chunks
      auto chunks = [] (size_t len) { return min<size_t> (256, len/4096 + 1); };
      auto pfor = [&] (size_t len, const std::function<void(size_t, size_t, size_t)> & f)
      {
        size_t nc = chunks(len);
        ParallelFor (nc, [&] (size_t c) { f (len*c/nc, len*(c+1)/nc, c); });
      };
      auto nrm = [&] (FlatVector<> a)
      {
        size_t nc = chunks(a.Size());
        Array<double> part(nc);
        pfor (a.Size(), [&] (size_t i0, size_t i1, size_t c)
              { double s = 0; for (size_t i = i0; i < i1; i++) s += a(i)*a(i); part[c] = s; });
        double s = 0;
        for (double p : part) s += p;
        return sqrt(s);
      };
      auto symortho = [] (double a, double b, double & c, double & s, double & r)
      {
        auto sgn = [] (double v) { return v > 0 ? 1.0 : (v < 0 ? -1.0 : 0.0); };
        if (b == 0) { c = sgn(a); s = 0; r = fabs(a); }
        else if (a == 0) { c = 0; s = sgn(b); r = fabs(b); }
        else if (fabs(b) > fabs(a))
          { double tau = a/b; s = sgn(b)/sqrt(1+tau*tau); c = s*tau; r = b/s; }
        else
          { double tau = b/a; c = sgn(a)/sqrt(1+tau*tau); s = c*tau; r = a/c; }
      };
      const double eps = numeric_limits<double>::epsilon();
      double atol = tol, btol = tol, ctol = 1e-8;
      Vector<> u(m), v(n), w(n), tu(m), tv(n);
      x = 0.0;
      u = b;
      double bnorm = nrm(b), beta = bnorm, alfa = 0;
      auto scale = [&] (FlatVector<> a, double f)
      { pfor (a.Size(), [&] (size_t i0, size_t i1, size_t) { for (size_t i = i0; i < i1; i++) a(i) *= f; }); };
      if (beta > 0) { scale (u, 1/beta); rmatvec (u, v); alfa = nrm(v); }
      else return 0;
      if (alfa > 0) scale (v, 1/alfa);
      w = v;
      double rhobar = alfa, phibar = beta, anorm = 0, ddnorm = 0, res2 = 0, xxnorm = 0, z = 0, cs2 = -1, sn2 = 0;
      double arnorm = alfa*beta;
      if (arnorm == 0) return 0;
      int itn = 0, istop = 0;
      while (itn < iterlim)
        {
          itn++;
          matvec (v, tu);
          pfor (m, [&] (size_t i0, size_t i1, size_t) { for (size_t i = i0; i < i1; i++) u(i) = tu(i) - alfa*u(i); });
          beta = nrm(u);
          if (beta > 0)
            {
              scale (u, 1/beta);
              anorm = sqrt(anorm*anorm + alfa*alfa + beta*beta);
              rmatvec (u, tv);
              pfor (n, [&] (size_t i0, size_t i1, size_t) { for (size_t i = i0; i < i1; i++) v(i) = tv(i) - beta*v(i); });
              alfa = nrm(v);
              if (alfa > 0) scale (v, 1/alfa);
            }
          double cs, sn, rho;
          symortho (rhobar, beta, cs, sn, rho);
          double theta = sn*alfa;
          rhobar = -cs*alfa;
          double phi = cs*phibar;
          phibar = sn*phibar;
          double tau = sn*phi;
          double t1 = phi/rho, t2 = -theta/rho;
          double idk = 1/rho;
          Array<double> ddp(chunks(n));
          pfor (n, [&] (size_t i0, size_t i1, size_t c)
                {
                  double dd = 0;
                  for (size_t i = i0; i < i1; i++)
                    {
                      double dk = idk*w(i);
                      dd += dk*dk;
                      x(i) += t1*w(i);
                      w(i) = v(i) + t2*w(i);
                    }
                  ddp[c] = dd;
                });
          for (double dd : ddp) ddnorm += dd;
          double delta = sn2*rho;
          double gambar = -cs2*rho;
          double rhs = phi - delta*z;
          double zbar = rhs/gambar;
          double xnorm = sqrt(xxnorm + zbar*zbar);
          double gamma = sqrt(gambar*gambar + theta*theta);
          cs2 = gambar/gamma;
          sn2 = theta/gamma;
          z = rhs/gamma;
          xxnorm += z*z;
          double acond = anorm*sqrt(ddnorm);
          double res1 = phibar*phibar;
          double rnorm = sqrt(res1 + res2);
          arnorm = alfa*fabs(tau);
          double test1 = rnorm/bnorm;
          double test2 = arnorm/(anorm*rnorm + eps);
          double test3 = 1/(acond + eps);
          double tt1 = test1/(1 + anorm*xnorm/bnorm);
          double rtol = btol + atol*anorm*xnorm/bnorm;
          if (itn >= iterlim) istop = 7;
          if (1 + test3 <= 1) istop = 6;
          if (1 + test2 <= 1) istop = 5;
          if (1 + tt1 <= 1) istop = 4;
          if (test3 <= ctol) istop = 3;
          if (test2 <= atol) istop = 2;
          if (test1 <= rtol) istop = 1;
          if (istop != 0) break;
        }
      return itn;
    }

    struct RdRef
    {
      int ndE = 0, ndH = 0;
      Array<std::array<int,3>> loc;
      Array<Mat<3,3>> vhat;
      Array<double> wE;
      Array<Vec<3>> xE;
      Array<int> ownE, ownDof;
      Matrix<> cref;               // ndH x ndE
      Array<Matrix<>> sH;          // ndH x 3 per H point
      Array<double> wH;
      Array<Vec<3>> xH;
      Array<Matrix<>> msym;        // (a,b), a<=b: sum_q w S_a S_b^T (+ transpose for a<b)
      Array<int> compOf;           // components of the lumped H mass
      Array<Array<int>> comps;
      Array<double> fw;            // face points
      Array<Vec<3>> fx, fnu;
      Array<Matrix<>> fsh;         // ndE x 3
    };

    struct TetGeo
    {
      int vn[4];
      Vec<3> V[4];
      Mat<3,3> jinv;
      double det, sgn;
      int cls;
    };

    inline Vec<3> PhysPoint (const TetGeo & g, Vec<3> xr)
    {
      double lam[4] = { xr(0), xr(1), xr(2), 1.0 - ((xr(0) + xr(1)) + xr(2)) };
      Vec<3> x = 0.0;
      for (int j = 0; j < 4; j++) x += lam[j] * g.V[j];
      return x;
    }

    void CalcRdRef (const HCurlDualCells & fesE, const HCurlPrimalCells & fesH,
                    ElementId ei, RdRef & rd, LocalHeap & lh)
    {
      HeapReset hr(lh);
      auto & felE = dynamic_cast<const HCurlFiniteElement<3>&> (fesE.GetFE(ei, lh));
      auto & felH = dynamic_cast<const HCurlFiniteElement<3>&> (fesH.GetFE(ei, lh));
      int ndE = felE.GetNDof(), ndH = felH.GetNDof();
      rd.ndE = ndE; rd.ndH = ndH;

      IntegrationRule irE = std::move(fesE.GetIntegrationRules()[ET_TET]);
      IntegrationRule irH = std::move(fesH.GetIntegrationRules()[ET_TET]);
      int nqE = irE.Size(), nqH = irH.Size();
      if (3*nqE != ndE) throw Exception ("ConsistentMassesMaxwell3DRD: 3 dofs per E node expected");

      Matrix<> shapeE(ndE, 3), shapeH(ndH, 3), curlH(ndH, 3);
      rd.loc.SetSize(nqE); rd.vhat.SetSize(nqE); rd.wE.SetSize(nqE); rd.xE.SetSize(nqE);
      rd.ownE.SetSize(nqE); rd.ownDof.SetSize(ndE);
      Array<int> used(ndE); used = 0;
      for (int q = 0; q < nqE; q++)
        {
          felE.CalcShape (irE[q], shapeE);
          int cnt = 0;
          for (int i = 0; i < ndE; i++)
            if (L2Norm (shapeE.Row(i)) > 1e-10)
              {
                if (cnt == 3) throw Exception ("ConsistentMassesMaxwell3DRD: more than 3 dofs at an E node");
                rd.loc[q][cnt] = i;
                rd.vhat[q].Row(cnt) = shapeE.Row(i);
                used[i]++;
                cnt++;
              }
          if (cnt != 3) throw Exception ("ConsistentMassesMaxwell3DRD: less than 3 dofs at an E node");
          rd.xE[q] = Vec<3> (irE[q](0), irE[q](1), irE[q](2));
          rd.wE[q] = irE[q].Weight();
          double lam[4] = { rd.xE[q](0), rd.xE[q](1), rd.xE[q](2), 1.0 - ((rd.xE[q](0) + rd.xE[q](1)) + rd.xE[q](2)) };
          int o = 0;
          for (int j = 1; j < 4; j++) if (lam[j] > lam[o]) o = j;
          rd.ownE[q] = o;
          for (int c = 0; c < 3; c++) rd.ownDof[rd.loc[q][c]] = o;
        }
      for (int i = 0; i < ndE; i++)
        if (used[i] != 1) throw Exception ("ConsistentMassesMaxwell3DRD: E basis not nodal, dof "+ToString(i)+" used "+ToString(used[i])+" times, nqE "+ToString(nqE));

      // weak curl on the reference element
      auto irs = ngcomp::GetIntegrationRules (2*fesE.GetOrder()+4);
      const IntegrationRule & irvol = irs[ET_TET];
      const IntegrationRule & irtrig = irs[ET_TRIG];
      rd.cref.SetSize (ndH, ndE);
      rd.cref = 0.0;
      for (auto & ip : irvol)
        {
          felE.CalcShape (ip, shapeE);
          felH.CalcCurlShape (ip, curlH);
          rd.cref += ip.Weight() * curlH * Trans(shapeE);
        }
      Facet2ElementTrafo f2el(ET_TET);
      int ntrig = irtrig.Size();
      rd.fw.SetSize (4*ntrig); rd.fx.SetSize (4*ntrig); rd.fnu.SetSize (4*ntrig); rd.fsh.SetSize (4*ntrig);
      for (int f = 0; f < 4; f++)
        {
          auto pnt = [&] (double s, double t)
          {
            IntegrationPoint ipv = f2el(f, IntegrationPoint(s,t,0,0));
            return Vec<3> (ipv(0), ipv(1), ipv(2));
          };
          Vec<3> p0 = pnt(0,0);
          Vec<3> nu = Cross (Vec<3>(pnt(1,0)-p0), Vec<3>(pnt(0,1)-p0));
          if (InnerProduct (nu, Vec<3>(p0-Vec<3>(0.25,0.25,0.25))) < 0) nu *= -1;
          for (int k = 0; k < ntrig; k++)
            {
              IntegrationPoint ip = f2el(f, irtrig[k]);
              felE.CalcShape (ip, shapeE);
              felH.CalcShape (ip, shapeH);
              int fp = f*ntrig + k;
              rd.fw[fp] = irtrig[k].Weight();
              rd.fx[fp] = Vec<3> (ip(0), ip(1), ip(2));
              rd.fnu[fp] = nu;
              rd.fsh[fp].SetSize (ndE, 3);
              rd.fsh[fp] = shapeE;
              for (int i = 0; i < ndE; i++)
                {
                  Vec<3> nxphi = rd.fw[fp] * Cross (nu, Vec<3>(shapeE.Row(i)));
                  for (int r = 0; r < ndH; r++)
                    rd.cref(r,i) += InnerProduct (shapeH.Row(r), nxphi);
                }
            }
        }

      // lumped H mass: M = det sum_{a<=b} G_ab msym_ab, G = jinv jinv^T
      rd.sH.SetSize(nqH); rd.wH.SetSize(nqH); rd.xH.SetSize(nqH);
      Array<Matrix<>> mfull(9);
      for (auto & mm : mfull) { mm.SetSize (ndH, ndH); mm = 0.0; }
      for (int q = 0; q < nqH; q++)
        {
          felH.CalcShape (irH[q], shapeH);
          for (int i = 0; i < ndH; i++)
            for (int j = 0; j < 3; j++)
              if (fabs(shapeH(i,j)) < 1e-10) shapeH(i,j) = 0;
          rd.sH[q].SetSize (ndH, 3);
          rd.sH[q] = shapeH;
          rd.wH[q] = irH[q].Weight();
          rd.xH[q] = Vec<3> (irH[q](0), irH[q](1), irH[q](2));
          for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
              for (int i = 0; i < ndH; i++)
                if (shapeH(i,a) != 0)
                  for (int j = 0; j < ndH; j++)
                    mfull[3*a+b](i,j) += rd.wH[q] * shapeH(i,a) * shapeH(j,b);
        }
      rd.msym.SetSize(6);
      int idx = 0;
      for (int a = 0; a < 3; a++)
        for (int b = a; b < 3; b++)
          {
            rd.msym[idx].SetSize (ndH, ndH);
            if (a == b) rd.msym[idx] = mfull[3*a+a];
            else rd.msym[idx] = mfull[3*a+b] + mfull[3*b+a];
            idx++;
          }
      Array<int> par(ndH);
      for (int i = 0; i < ndH; i++) par[i] = i;
      auto find = [&] (int i) { while (par[i] != i) i = par[i] = par[par[i]]; return i; };
      for (int s = 0; s < 6; s++)
        for (int i = 0; i < ndH; i++)
          for (int j = 0; j < ndH; j++)
            if (rd.msym[s](i,j) != 0)
              {
                int ri = find(i), rj = find(j);
                if (ri != rj) par[ri] = rj;
              }
      rd.compOf.SetSize(ndH); rd.compOf = -1;
      int ncomp = 0;
      for (int i = 0; i < ndH; i++)
        if (find(i) == i) rd.compOf[i] = ncomp++;
      for (int i = 0; i < ndH; i++) rd.compOf[i] = rd.compOf[find(i)];
      rd.comps.SetSize(ncomp);
      for (int i = 0; i < ndH; i++) rd.comps[rd.compOf[i]].Append(i);
    }

    // lumped H mass and its inverse on one element
    void HLumped (const RdRef & rd, const TetGeo & g, FlatMatrix<> M0, FlatMatrix<> W0, LocalHeap & lh)
    {
      Mat<3,3> G = g.jinv * Trans(g.jinv);
      M0 = 0.0;
      int idx = 0;
      for (int a = 0; a < 3; a++)
        for (int b = a; b < 3; b++)
          M0 += (g.det * G(a,b)) * rd.msym[idx++];
      W0 = 0.0;
      for (auto & cd : rd.comps)
        {
          HeapReset hr(lh);
          int nc = cd.Size();
          FlatMatrix<> blk(nc, nc, lh);
          for (int i = 0; i < nc; i++)
            for (int j = 0; j < nc; j++) blk(i,j) = M0(cd[i], cd[j]);
          CalcInverse (blk);
          for (int i = 0; i < nc; i++)
            for (int j = 0; j < nc; j++) W0(cd[i], cd[j]) = blk(i,j);
        }
    }

    // exact face term of the potentials: face(i,k) = int_dT e_i . (q_k x n)
    void CalcFace (const RdRef & rd, const TetGeo & g, FlatMatrix<> face, LocalHeap & lh)
    {
      HeapReset hr(lh);
      face = 0.0;
      FlatMatrix<> G(3, NF, lh), tmp(rd.ndE, NF, lh);
      for (int fp = 0; fp < rd.fw.Size(); fp++)
        {
          Vec<3> x = PhysPoint (g, rd.fx[fp]);
          Vec<3> nv = Trans(g.jinv) * rd.fnu[fp];
          for (int k = 0; k < NF; k++)
            {
              Vec<3> w = Cross (FieldQ (k, x), nv);
              Vec<3> gk = g.jinv * w;
              for (int c = 0; c < 3; c++) G(c,k) = gk(c);
            }
          tmp = rd.fsh[fp] * G;
          face += (rd.fw[fp] * g.det) * tmp;
        }
    }

    // per tet: J (row-major) and x0 of the affine map; per class and local dof: nodal direction tau and reference position xi
    struct AffData
    {
      int nd = 0;
      Array<double> aff;
      Array<short> cls;
      Array<double> ref;
    };

    // nodal interpolants of the 11 fields (constants, d.(L_k (x-xc))) at dof `code` = tet<<8 | local
    inline void NodalFields (const AffData & g, int code, const Vec<3> & xc, double * F)
    {
      int t = code >> 8, l = code & 255;
      const double * A = &g.aff[12*t];
      const double * r = &g.ref[(size_t(g.cls[t])*g.nd + l)*6];
      double d[3], z[3];
      for (int i = 0; i < 3; i++)
        {
          d[i] = A[3*i]*r[0] + A[3*i+1]*r[1] + A[3*i+2]*r[2];
          z[i] = A[9+i] + A[3*i]*r[3] + A[3*i+1]*r[4] + A[3*i+2]*r[5] - xc(i);
          F[i] = d[i];
        }
      F[3] = d[0]*z[1]; F[4] = d[0]*z[2]; F[5] = d[1]*z[0]; F[6] = d[1]*z[2]; F[7] = d[2]*z[0]; F[8] = d[2]*z[1];
      F[9] = d[0]*z[0] - d[1]*z[1]; F[10] = d[1]*z[1] - d[2]*z[2];
    }

    // W0 + [N, u] K [N, u]^T per cell, N evaluated from the element geometry
    class GeomFreeLowRankCellMatrix : public BaseMatrix
    {
      shared_ptr<SparseMatrix<double>> w0;
      shared_ptr<AffData> geo;
      Table<int> cells, codes;
      Array<Vec<3>> xc;
      Array<Matrix<>> umat, kmat;
    public:
      GeomFreeLowRankCellMatrix (shared_ptr<SparseMatrix<double>> aw0, shared_ptr<AffData> ageo,
                                 Table<int> && acells, Table<int> && acodes, Array<Vec<3>> && axc,
                                 Array<Matrix<>> && aumat, Array<Matrix<>> && akmat)
        : w0(aw0), geo(ageo), cells(std::move(acells)), codes(std::move(acodes)), xc(std::move(axc)),
          umat(std::move(aumat)), kmat(std::move(akmat)) { }

      bool IsComplex() const override { return false; }
      int VHeight() const override { return w0->VHeight(); }
      int VWidth() const override { return w0->VWidth(); }
      AutoVector CreateRowVector () const override { return w0->CreateRowVector(); }
      AutoVector CreateColVector () const override { return w0->CreateColVector(); }
      VecFormat RowFormat () const override { return w0->RowFormat(); }
      VecFormat ColFormat () const override { return w0->ColFormat(); }

      void MultAdd (double s, const BaseVector & x, BaseVector & y) const override
      {
        static Timer t("GeomFreeLowRankCellMatrix::MultAdd"); RegionTimer reg(t);
        w0->MultAdd (s, x, y);
        auto fx = x.FV<double>();
        auto fy = y.FV<double>();
        ParallelFor (cells.Size(), [&] (size_t c)
          {
            FlatArray<int> J = cells[c];
            int nc = J.Size();
            if (nc == 0) return;
            FlatArray<int> cd = codes[c];
            const Matrix<> & u = umat[c];
            int r = u.Width();
            LocalHeap & lh = TLHeap(); HeapReset hr(lh);
            FlatVector<> cc(NF+r, lh), dd(NF+r, lh);
            const Vec<3> & xcc = xc[c];
            cc = 0.0;
            // dofs sorted by owner element: moments in reference coordinates, mapped once per run
            for (int i = 0; i < nc; )
              {
                int t = cd[i] >> 8, j = i;
                const double * Jm = &geo->aff[12*t];
                const double * rt = &geo->ref[size_t(geo->cls[t])*geo->nd*6];
                double m0[3] = { 0, 0, 0 }, M[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
                for ( ; j < nc && (cd[j] >> 8) == t; j++)
                  {
                    const double * q = rt + (cd[j] & 255)*6;
                    double xj = fx(J[j]);
                    for (int a = 0; a < 3; a++)
                      {
                        double xt = xj*q[a];
                        m0[a] += xt;
                        for (int b = 0; b < 3; b++) M[3*a+b] += xt*q[3+b];
                      }
                    for (int k = 0; k < r; k++) cc(NF+k) += xj * u(j,k);
                  }
                double Jm0[3], JM[9], P[9], w[3];
                for (int a = 0; a < 3; a++)
                  {
                    Jm0[a] = Jm[3*a]*m0[0] + Jm[3*a+1]*m0[1] + Jm[3*a+2]*m0[2];
                    w[a] = Jm[9+a] - xcc(a);
                    for (int b = 0; b < 3; b++)
                      JM[3*a+b] = Jm[3*a]*M[b] + Jm[3*a+1]*M[3+b] + Jm[3*a+2]*M[6+b];
                  }
                for (int a = 0; a < 3; a++)
                  for (int b = 0; b < 3; b++)
                    P[3*a+b] = JM[3*a]*Jm[3*b] + JM[3*a+1]*Jm[3*b+1] + JM[3*a+2]*Jm[3*b+2] + Jm0[a]*w[b];
                for (int a = 0; a < 3; a++) cc(a) += Jm0[a];
                cc(3) += P[1]; cc(4) += P[2]; cc(5) += P[3]; cc(6) += P[5]; cc(7) += P[6]; cc(8) += P[7];
                cc(9) += P[0] - P[4]; cc(10) += P[4] - P[8];
                i = j;
              }
            dd = kmat[c] * cc;
            double Ls[9] = { dd(9), dd(3), dd(4), dd(5), -dd(9)+dd(10), dd(6), dd(7), dd(8), -dd(10) };
            for (int i = 0; i < nc; )
              {
                int t = cd[i] >> 8, j = i;
                const double * Jm = &geo->aff[12*t];
                const double * rt = &geo->ref[size_t(geo->cls[t])*geo->nd*6];
                double v[3], g[3], LJ[9], G[9];
                double w[3] = { Jm[9]-xcc(0), Jm[10]-xcc(1), Jm[11]-xcc(2) };
                for (int a = 0; a < 3; a++) v[a] = dd(a) + Ls[3*a]*w[0] + Ls[3*a+1]*w[1] + Ls[3*a+2]*w[2];
                for (int a = 0; a < 3; a++)
                  {
                    g[a] = Jm[a]*v[0] + Jm[3+a]*v[1] + Jm[6+a]*v[2];
                    for (int b = 0; b < 3; b++)
                      LJ[3*a+b] = Ls[3*a]*Jm[b] + Ls[3*a+1]*Jm[3+b] + Ls[3*a+2]*Jm[6+b];
                  }
                for (int a = 0; a < 3; a++)
                  for (int b = 0; b < 3; b++)
                    G[3*a+b] = Jm[a]*LJ[b] + Jm[3+a]*LJ[3+b] + Jm[6+a]*LJ[6+b];
                for ( ; j < nc && (cd[j] >> 8) == t; j++)
                  {
                    const double * q = rt + (cd[j] & 255)*6;
                    double a = 0;
                    for (int k = 0; k < 3; k++)
                      a += q[k] * (g[k] + G[3*k]*q[3] + G[3*k+1]*q[4] + G[3*k+2]*q[5]);
                    for (int k = 0; k < r; k++) a += u(j,k) * dd(NF+k);
                    fy(J[j]) += s * a;
                  }
                i = j;
              }
          }, TasksPerThread(4));
      }
      void MultTransAdd (double s, const BaseVector & x, BaseVector & y) const override
      { MultAdd (s, x, y); }
    };

    struct NodeBlock { int d[3]; Mat<3,3> mass; };
  }


  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMassesMaxwell3DRD (shared_ptr<HCurlDualCells> fesE, shared_ptr<HCurlPrimalCells> fesH,
                               int iters, double tol, LocalHeap & lh, bool matfree)
  {
    static Timer timer("ConsistentMassesMaxwell3DRD"); RegionTimer reg(timer);
    static Timer tsetup("RD - setup"), tE("RD - E conditions"), tlsqrE("RD - E lsqr"),
      tlow("RD - E low rank"), tH("RD - H conditions"), tlsqrH("RD - H lsqr"), tHfin("RD - H secant");

    auto ma = fesE->GetMeshAccess();
    if (ma->GetDimension() != 3) throw Exception ("ConsistentMassesMaxwell3DRD: 3D only");
    if (fesE->GetOrder() != 1 || fesH->GetOrder() != 1)
      throw Exception ("ConsistentMassesMaxwell3DRD: order 1 only");
    size_t ne = ma->GetNE(VOL), nv = ma->GetNV(), nE = fesE->GetNDof(), nH = fesH->GetNDof();

    // ---------------- geometry, reference data
    tsetup.Start();
    Array<TetGeo> geo(ne);
    Array<RdRef> refs;
    Array<int> clsmap(0);
    int maxcls = 0;
    for (size_t i = 0; i < ne; i++)
      {
        HeapReset hr(lh);
        ElementId ei(VOL, i);
        auto vnums = ma->GetElement(ei).Vertices();
        auto & g = geo[i];
        for (int j = 0; j < 4; j++) { g.vn[j] = vnums[j]; g.V[j] = ma->GetPoint<3>(vnums[j]); }
        auto & trafo = ma->GetTrafo (ei, lh);
        MappedIntegrationPoint<3,3> mip(IntegrationPoint(0.25,0.25,0.25), trafo);
        g.jinv = mip.GetJacobianInverse();
        g.det = fabs(mip.GetJacobiDet());
        g.sgn = mip.GetJacobiDet() > 0 ? 1 : -1;
        g.cls = ET_trait<ET_TET>::GetClassNr (vnums);
        maxcls = max(maxcls, g.cls);
      }
    refs.SetSize (maxcls+1);
    Array<bool> have(maxcls+1); have = false;
    for (size_t i = 0; i < ne; i++)
      if (!have[geo[i].cls])
        {
          CalcRdRef (*fesE, *fesH, ElementId(VOL, i), refs[geo[i].cls], lh);
          have[geo[i].cls] = true;
        }
    int ndE = refs[geo[0].cls].ndE, ndH = refs[geo[0].cls].ndH;

    Array<int> dE(ne*ndE), dH(ne*ndH);
    {
      Array<DofId> dofs;
      for (size_t i = 0; i < ne; i++)
        {
          fesE->GetDofNrs (ElementId(VOL,i), dofs);
          for (int j = 0; j < ndE; j++) dE[i*ndE+j] = dofs[j];
          fesH->GetDofNrs (ElementId(VOL,i), dofs);
          for (int j = 0; j < ndH; j++) dH[i*ndH+j] = dofs[j];
        }
    }
    auto DE = [&] (size_t t) { return FlatArray<int>(ndE, &dE[t*ndE]); };
    auto DH = [&] (size_t t) { return FlatArray<int>(ndH, &dH[t*ndH]); };

    auto irs6 = ngcomp::GetIntegrationRules (6);
    const IntegrationRule & ir6 = irs6[ET_TET];
    int nq6 = ir6.Size();
    Array<int> rown(nq6);
    for (int q = 0; q < nq6; q++)
      {
        double lam[4] = { ir6[q](0), ir6[q](1), ir6[q](2), 1.0 - ((ir6[q](0) + ir6[q](1)) + ir6[q](2)) };
        int o = 0;
        for (int j = 1; j < 4; j++) if (lam[j] > lam[o]) o = j;
        rown[q] = o;
      }
    Array<Vec<3>> vpts(nv);
    for (size_t v = 0; v < nv; v++) vpts[v] = ma->GetPoint<3>(v);

    // ---------------- E: nodes, lumped mass, interpolation of the fields and potentials
    Array<Vec<3>> pos(nE);
    Array<int> cell(nE); cell = -1;
    Matrix<> Rint(nE, 2*NF);
    Rint = 0.0;
    Array<NodeBlock> nodeblocks;
    nodeblocks.SetAllocSize (ne*refs[geo[0].cls].loc.Size());
    for (size_t t = 0; t < ne; t++)
      {
        auto & g = geo[t]; auto & rd = refs[g.cls];
        auto dofs = DE(t);
        for (int q = 0; q < rd.loc.Size(); q++)
          {
            Vec<3> x = PhysPoint (g, rd.xE[q]);
            Mat<3,3> phi = rd.vhat[q] * g.jinv;        // rows: mapped shapes
            double w = rd.wE[q] * g.det;
            NodeBlock nb;
            nb.mass = w * phi * Trans(phi);
            for (int j = 0; j < 3; j++)
              {
                int gd = dofs[rd.loc[q][j]];
                nb.d[j] = gd;
                pos[gd] = x;
                cell[gd] = g.vn[rd.ownE[q]];
                Vec<3> pj = phi.Row(j);
                for (int k = 0; k < NF; k++)
                  {
                    Rint(gd, k) += w * InnerProduct (pj, FieldP(k, x));
                    Rint(gd, NF+k) += w * InnerProduct (pj, FieldQ(k, x));
                  }
              }
            nodeblocks.Append (nb);
          }
      }

    // components of the lumped E mass
    Array<int> comp(nE);
    for (size_t i = 0; i < nE; i++) comp[i] = i;
    auto find = [&] (int i) { while (comp[i] != i) { comp[i] = comp[comp[i]]; i = comp[i]; } return i; };
    for (auto & nb : nodeblocks)
      for (int j = 1; j < 3; j++)
        {
          int a = find(nb.d[0]), b = find(nb.d[j]);
          if (a != b) comp[max(a,b)] = min(a,b);
        }
    Array<int> compnr(nE); compnr = -1;
    int ncomp = 0;
    for (size_t i = 0; i < nE; i++)
      if (find(i) == int(i)) compnr[i] = ncomp++;
    Array<int> compof(nE);
    for (size_t i = 0; i < nE; i++) compof[i] = compnr[find(i)];
    TableCreator<int> creatorc(ncomp);
    for ( ; !creatorc.Done(); creatorc++)
      for (size_t i = 0; i < nE; i++) creatorc.Add (compof[i], i);
    Table<int> comps = creatorc.MoveTable();
    Array<int> locc(nE);
    for (int c = 0; c < ncomp; c++)
      for (int j = 0; j < comps[c].Size(); j++) locc[comps[c][j]] = j;
    Array<Matrix<>> m0comp(ncomp), w0comp(ncomp);
    for (int c = 0; c < ncomp; c++) { m0comp[c].SetSize(comps[c].Size(), comps[c].Size()); m0comp[c] = 0.0; }
    Vector<> medg(nE); medg = 0.0;
    for (auto & nb : nodeblocks)
      {
        auto & mc = m0comp[compof[nb.d[0]]];
        for (int i = 0; i < 3; i++)
          {
            medg(nb.d[i]) += nb.mass(i,i);
            for (int j = 0; j < 3; j++) mc(locc[nb.d[i]], locc[nb.d[j]]) += nb.mass(i,j);
          }
      }
    nodeblocks.SetSize(0);
    ParallelFor (ncomp, [&] (size_t c)
      {
        w0comp[c] = m0comp[c];
        CalcInverse (w0comp[c]);
      });

    // interpolants: N (fields), e0 (potentials)
    Matrix<> Eint(nE, 2*NF);
    ParallelFor (ncomp, [&] (size_t c)
      {
        FlatArray<int> cd = comps[c];
        for (int a = 0; a < cd.Size(); a++)
          for (int k = 0; k < 2*NF; k++)
            {
              double s = 0;
              for (int b = 0; b < cd.Size(); b++) s += w0comp[c](a,b) * Rint(cd[b], k);
              Eint(cd[a], k) = s;
            }
      });
    Matrix<> Ng(nE, NF), e0g(nE, NF);
    for (size_t i = 0; i < nE; i++)
      for (int k = 0; k < NF; k++) { Ng(i,k) = Eint(i,k); e0g(i,k) = Eint(i,NF+k); }
    Eint.SetSize(0,0); Rint.SetSize(0,0);

    // H: interpolants of fields (NH) and potentials (h0), constants + positions
    Matrix<> NHg(nH, NF), h0g(nH, NF), posH(nH, 3);
    ParallelForRange (ne, [&] (IntRange myrange)
      {
        LocalHeap mylh = lh.Split();
        for (size_t t : myrange)
          {
            HeapReset hr(mylh);
            auto & g = geo[t]; auto & rd = refs[g.cls];
            auto dofs = DH(t);
            FlatMatrix<> M0(ndH, ndH, mylh), W0(ndH, ndH, mylh);
            HLumped (rd, g, M0, W0, mylh);
            int nfun = 2*NF + 9;
            FlatMatrix<> R(ndH, nfun, mylh), Y(ndH, nfun, mylh);
            R = 0.0;
            for (int q = 0; q < rd.sH.Size(); q++)
              {
                Vec<3> x = PhysPoint (g, rd.xH[q]);
                double w = rd.wH[q] * g.det;
                FlatMatrix<> gv(3, nfun, mylh);
                for (int k = 0; k < NF; k++)
                  {
                    Vec<3> a = g.jinv * FieldP(k, x), b = g.jinv * FieldQ(k, x);
                    for (int c = 0; c < 3; c++) { gv(c,k) = a(c); gv(c,NF+k) = b(c); }
                  }
                for (int a = 0; a < 3; a++)
                  for (int b = 0; b < 3; b++)
                    {
                      Vec<3> e = 0.0; e(b) = x(a);
                      Vec<3> ge = g.jinv * e;
                      for (int c = 0; c < 3; c++) gv(c, 2*NF+3*a+b) = ge(c);
                    }
                FlatMatrix<> tmp(ndH, nfun, mylh);
                tmp = rd.sH[q] * gv;
                R += w * tmp;
              }
            Y = W0 * R;
            for (int r = 0; r < ndH; r++)
              {
                int gd = dofs[r];
                for (int k = 0; k < NF; k++) { NHg(gd,k) = Y(r,k); h0g(gd,k) = Y(r,NF+k); }
                double nn = 0;
                for (int b = 0; b < 3; b++) nn += sqr(Y(r,b));
                for (int a = 0; a < 3; a++)
                  {
                    double s = 0;
                    for (int b = 0; b < 3; b++) s += Y(r, 2*NF+3*a+b) * Y(r,b);
                    posH(gd,a) = s/nn;
                  }
              }
          }
      });
    // geometry-free nodal data of the E and H dofs
    auto affE = make_shared<AffData>(), affH = make_shared<AffData>();
    Array<int> ownCode(nE); ownCode = -1;
    {
      if (ndE > 256 || ndH > 256 || ne >= (size_t(1) << 22)) throw Exception ("ConsistentMassesMaxwell3DRD: matfree packing exceeded");
      affE->nd = ndE; affH->nd = ndH;
      for (auto a : { affE, affH })
        {
          a->aff.SetSize(12*ne); a->cls.SetSize(ne);
          a->ref.SetSize ((maxcls+1)*a->nd*6); a->ref = 0.0;
        }
      for (size_t t = 0; t < ne; t++)
        {
          auto & g = geo[t];
          for (auto a : { affE, affH })
            {
              for (int i = 0; i < 3; i++)
                {
                  for (int j = 0; j < 3; j++) a->aff[12*t+3*i+j] = g.V[j](i) - g.V[3](i);
                  a->aff[12*t+9+i] = g.V[3](i);
                }
              a->cls[t] = g.cls;
            }
          for (int i = 0; i < ndE; i++)
            if (ownCode[dE[t*ndE+i]] < 0) ownCode[dE[t*ndE+i]] = (t<<8) | i;
        }
      for (int c = 0; c <= maxcls; c++)
        if (have[c])
          {
            auto & rd = refs[c];
            for (int q = 0; q < rd.loc.Size(); q++)
              {
                Mat<3,3> ti = Inv (Trans(rd.vhat[q]));
                for (int j = 0; j < 3; j++)
                  {
                    double * r = &affE->ref[(size_t(c)*ndE + rd.loc[q][j])*6];
                    for (int k = 0; k < 3; k++) { r[k] = ti(j,k); r[3+k] = rd.xE[q](k); }
                  }
              }
            TetGeo gI;
            gI.jinv = Id<3>(); gI.det = 1; gI.sgn = 1;
            HeapReset hr(lh);
            FlatMatrix<> M0(ndH, ndH, lh), W0(ndH, ndH, lh), R1(ndH, 3, lh), X0(ndH, 3, lh), R2(ndH, 9, lh), Y2(ndH, 9, lh);
            HLumped (rd, gI, M0, W0, lh);
            R1 = 0.0; R2 = 0.0;
            for (int q = 0; q < rd.sH.Size(); q++)
              {
                R1 += rd.wH[q] * rd.sH[q];
                for (int a = 0; a < 3; a++)
                  for (int b = 0; b < 3; b++)
                    for (int r = 0; r < ndH; r++) R2(r, 3*a+b) += rd.wH[q] * rd.sH[q](r,b) * rd.xH[q](a);
              }
            X0 = W0 * R1; Y2 = W0 * R2;
            for (int r = 0; r < ndH; r++)
              {
                double nn = 0;
                for (int b = 0; b < 3; b++) nn += sqr(X0(r,b));
                double * rf = &affH->ref[(size_t(c)*ndH + r)*6];
                for (int b = 0; b < 3; b++) rf[b] = X0(r,b);
                for (int a = 0; a < 3; a++)
                  {
                    double sm = 0;
                    for (int b = 0; b < 3; b++) sm += Y2(r,3*a+b) * X0(r,b);
                    rf[3+a] = sm/nn;
                  }
              }
          }
    }
    tsetup.Stop();

    // ---------------- dual cells, incidences
    TableCreator<int> creatorcell(nv);
    for ( ; !creatorcell.Done(); creatorcell++)
      for (size_t i = 0; i < nE; i++)
        if (cell[i] >= 0) creatorcell.Add (cell[i], i);
    Table<int> cells = creatorcell.MoveTable();
    Array<int> locIn(nE); locIn = -1;
    for (size_t v = 0; v < nv; v++)
      for (int j = 0; j < cells[v].Size(); j++) locIn[cells[v][j]] = j;

    TableCreator<int> creatorvt(nv);
    for ( ; !creatorvt.Done(); creatorvt++)
      for (size_t t = 0; t < ne; t++)
        for (int j = 0; j < 4; j++) creatorvt.Add (geo[t].vn[j], t*4+j);
    Table<int> vtab = creatorvt.MoveTable();

    TableCreator<int> creatordt(nE);
    for ( ; !creatordt.Done(); creatordt++)
      for (size_t t = 0; t < ne; t++)
        for (int i = 0; i < ndE; i++) creatordt.Add (dE[t*ndE+i], t*ndE+i);
    Table<int> dofTets = creatordt.MoveTable();

    // ---------------- boundary vertices: admissible fields (natural condition)
    Array<int> bidx(nv); bidx = -1;
    Array<Matrix<>> Zb, Pib;
    {
      Array<Array<Vec<3>>> nrm(nv);
      size_t nse = ma->GetNE(BND);
      for (size_t i = 0; i < nse; i++)
        {
          ElementId ei(BND, i);
          auto vnums = ma->GetElement(ei).Vertices();
          if (vnums.Size() != 3) continue;
          Vec<3> p0 = vpts[vnums[0]], p1 = vpts[vnums[1]], p2 = vpts[vnums[2]];
          Vec<3> n = Cross (Vec<3>(p1-p0), Vec<3>(p2-p0));
          n *= 1/L2Norm(n);
          for (int j = 0; j < 3; j++)
            {
              auto & lst = nrm[vnums[j]];
              bool found = false;
              for (auto & n2 : lst) if (fabs(fabs(InnerProduct(n, n2)) - 1) < 1e-8) found = true;
              if (!found) lst.Append (n);
            }
        }
      for (size_t v = 0; v < nv; v++)
        if (nrm[v].Size())
          {
            Array<Vec<NF>> rows;
            for (auto & n : nrm[v])
              {
                Vec<3> e = 0.0;
                int imin = 0;
                for (int c = 1; c < 3; c++) if (fabs(n(c)) < fabs(n(imin))) imin = c;
                e(imin) = 1;
                Vec<3> t1 = Cross (n, e); t1 *= 1/L2Norm(t1);
                Vec<3> t2 = Cross (n, t1);
                Vec<NF> r = 0.0;
                for (int c = 0; c < 3; c++) r(c) = n(c);
                rows.Append (r);
                for (Vec<3> tt : { t1, t2 })
                  {
                    Vec<NF> r2 = 0.0;
                    for (int k = 0; k < 8; k++) r2(3+k) = InnerProduct (n, Vec<3>(LinMat(k) * tt));
                    rows.Append (r2);
                  }
              }
            Matrix<> B(NF, NF); B = 0.0;
            for (auto & r : rows)
              for (int i = 0; i < NF; i++)
                for (int j = 0; j < NF; j++) B(i,j) += r(i)*r(j);
            Vector<> lam(NF); Matrix<double,ColMajor> V(NF, NF);
            CalcEigenSymmetric (B, lam, V);
            double lmax = 0;
            for (int i = 0; i < NF; i++) lmax = max(lmax, lam(i));
            Array<int> nullv;
            for (int i = 0; i < NF; i++)
              if (lam(i) <= 1e-20*lmax) nullv.Append(i);
            Matrix<> Z(NF, nullv.Size()), Pi(NF, NF);
            for (int j = 0; j < nullv.Size(); j++)
              for (int i = 0; i < NF; i++) Z(i,j) = V(i, nullv[j]);
            Pi = Z * Trans(Z);
            bidx[v] = Zb.Size();
            Zb.Append (std::move(Z)); Pib.Append (std::move(Pi));
          }
    }

    // vertex-centred potentials at the H dofs of an element: hv(r,j) = nHc_r . q_j(posH_r - x0)
    auto BoundaryPot = [&] (FlatArray<int> dh, Vec<3> x0, FlatMatrix<> hv)
    {
      for (int r = 0; r < dh.Size(); r++)
        {
          Vec<3> xi = Vec<3>(posH.Row(dh[r])) - x0;
          Vec<3> nc = 0.0;
          for (int c = 0; c < 3; c++) nc(c) = NHg(dh[r], c);
          for (int j = 0; j < NF; j++) hv(r,j) = InnerProduct (nc, FieldQ(j, xi));
        }
    };

    // ---------------- E side: dual-cell conditions
    tE.Start();
    size_t nU = size_t(ndH)*NF;
    Array<double> Uall(ne*4*nU), Wall(ne*4*NF*NF), S0loc(ne*4*NF*NF), Grloc(ne*4*NF*NF);
    ParallelForRange (ne, [&] (IntRange myrange)
      {
        LocalHeap mylh = lh.Split();
        for (size_t t : myrange)
          {
            HeapReset hr(mylh);
            auto & g = geo[t]; auto & rd = refs[g.cls];
            auto dofsE = DE(t); auto dofsH = DH(t);
            FlatMatrix<> face(ndE, NF, mylh), M0(ndH, ndH, mylh), W0(ndH, ndH, mylh);
            CalcFace (rd, g, face, mylh);
            HLumped (rd, g, M0, W0, mylh);
            FlatMatrix<> Finv(ndH, ndH, mylh);
            InvSqrtFactor (M0, Finv, mylh);
            Vec<3> x0 = 0.25 * (g.V[0] + g.V[1] + g.V[2] + g.V[3]);
            FlatMatrix<> AT(NF, NF, mylh), ATi(NF, NF, mylh);
            Center (x0, AT);
            ATi = AT;
            CalcInverse (ATi);
            // field values at the quadrature points
            for (int v = 0; v < 4; v++)
              {
                HeapReset hr2(mylh);
                int nq = 0;
                for (int i = 0; i < ndE; i++) if (rd.ownDof[i] == v) nq++;
                FlatArray<int> qd(nq, mylh);
                nq = 0;
                for (int i = 0; i < ndE; i++) if (rd.ownDof[i] == v) qd[nq++] = i;
                FlatMatrix<> AD(NF, NF, mylh), NQ(nq, NF, mylh), CTq(ndH, nq, mylh);
                Center (g.V[v], AD);
                for (int j = 0; j < nq; j++)
                  {
                    for (int k = 0; k < NF; k++) NQ(j,k) = Ng(dofsE[qd[j]], k);
                    for (int r = 0; r < ndH; r++) CTq(r,j) = g.sgn * rd.cref(r, qd[j]);
                  }
                FlatMatrix<> P(ndH, NF, mylh), PA(ndH, NF, mylh), S0(NF, NF, mylh), tmp1(NF, NF, mylh), tmp2(NF, NF, mylh);
                P = CTq * NQ;
                PA = P * AD;
                FlatMatrix<> Uv(ndH, NF, &Uall[(t*4+v)*nU]);
                Uv = Finv * PA;
                FlatMatrix<> Wv(NF, NF, &Wall[(t*4+v)*NF*NF]);
                Wv = ATi * AD;

                FlatMatrix<> NQAD(nq, NF, mylh);
                if (bidx[g.vn[v]] < 0)
                  {
                    FlatMatrix<> h0l(ndH, NF, mylh), tm(nq, NF, mylh);
                    for (int r = 0; r < ndH; r++)
                      for (int k = 0; k < NF; k++) h0l(r,k) = h0g(dofsH[r], k);
                    tm = Trans(CTq) * h0l;
                    for (int j = 0; j < nq; j++)
                      for (int k = 0; k < NF; k++) tm(j,k) -= face(qd[j], k);
                    tmp1 = Trans(NQ) * tm;
                    tmp2 = Trans(AD) * tmp1;
                    S0 = tmp2 * AD;
                  }
                else
                  {
                    FlatMatrix<> hv(ndH, NF, mylh), tm(nq, NF, mylh);
                    BoundaryPot (dofsH, g.V[v], hv);
                    tm = Trans(CTq) * hv;
                    tmp1 = Trans(NQ) * tm;
                    S0 = Trans(AD) * tmp1;
                  }
                FlatMatrix<>(NF, NF, &S0loc[(t*4+v)*NF*NF]) = S0;

                FlatMatrix<> gm(NF, NF, mylh);
                gm = 0.0;
                for (int q = 0; q < nq6; q++)
                  if (rown[q] == v)
                    {
                      Vec<3> x = PhysPoint (g, Vec<3>(ir6[q](0), ir6[q](1), ir6[q](2)));
                      double w = ir6[q].Weight() * g.det;
                      Vec<3> fv[NF];
                      for (int k = 0; k < NF; k++) fv[k] = FieldP(k, x);
                      for (int a = 0; a < NF; a++)
                        for (int b = 0; b < NF; b++) gm(a,b) += w * InnerProduct (fv[a], fv[b]);
                    }
                tmp1 = Trans(AD) * gm;
                FlatMatrix<>(NF, NF, &Grloc[(t*4+v)*NF*NF]) = tmp1 * AD;
              }
          }
      });

    // right-hand side per vertex, boundary projection
    Vector<> rhsE(nv*NF*NF);
    ParallelFor (nv, [&] (size_t v)
      {
        LocalHeap & hl = TLHeap(); HeapReset hr(hl);
        FlatMatrix<> R(NF, NF, hl), tmp(NF, NF, hl);
        R = 0.0;
        for (int e : vtab[v])
          {
            R += FlatMatrix<>(NF, NF, &Grloc[e*NF*NF]);
            R -= FlatMatrix<>(NF, NF, &S0loc[e*NF*NF]);
          }
        if (bidx[v] >= 0) { tmp = Pib[bidx[v]] * R; R = tmp * Pib[bidx[v]]; }
        FlatMatrix<>(NF, NF, &rhsE(v*NF*NF)) = R;
      });
    S0loc.SetSize(0); Grloc.SetSize(0);

    LinOp matvecE = [&] (FlatVector<> z, FlatVector<> y)
    {
      ParallelFor (nv, [&] (size_t v)
        {
          LocalHeap & hl = TLHeap(); HeapReset hr(hl);
          FlatMatrix<> Y(NF, NF, hl), X(NF, NF, hl), tmp(NF, NF, hl);
          Y = 0.0;
          for (int e : vtab[v])
            {
              size_t t = e/4;
              FlatMatrix<> Zt(ndH, NF, &z(t*nU));
              FlatMatrix<> U(ndH, NF, &Uall[e*nU]), W(NF, NF, &Wall[e*NF*NF]);
              X = Trans(U) * Zt;
              tmp = X * W;
              Y += tmp;
            }
          if (bidx[v] >= 0) { tmp = Pib[bidx[v]] * Y; Y = tmp * Pib[bidx[v]]; }
          FlatMatrix<>(NF, NF, &y(v*NF*NF)) = Y;
        });
    };
    Vector<> rproj(nv*NF*NF);
    LinOp rmatvecE = [&] (FlatVector<> r, FlatVector<> z)
    {
      ParallelFor (nv, [&] (size_t v)
        {
          LocalHeap & hl = TLHeap(); HeapReset hr(hl);
          FlatMatrix<> R(NF, NF, &r(v*NF*NF)), Rp(NF, NF, &rproj(v*NF*NF)), tmp(NF, NF, hl);
          if (bidx[v] >= 0) { tmp = Pib[bidx[v]] * R; Rp = tmp * Pib[bidx[v]]; }
          else Rp = R;
        });
      ParallelFor (ne, [&] (size_t t)
        {
          LocalHeap & hl = TLHeap(); HeapReset hr(hl);
          FlatMatrix<> Zt(ndH, NF, &z(t*nU)), tmp(NF, NF, hl), add(ndH, NF, hl);
          Zt = 0.0;
          for (int j = 0; j < 4; j++)
            {
              int e = t*4+j;
              FlatMatrix<> U(ndH, NF, &Uall[e*nU]), W(NF, NF, &Wall[e*NF*NF]);
              FlatMatrix<> Rp(NF, NF, &rproj(geo[t].vn[j]*NF*NF));
              tmp = Rp * Trans(W);
              add = U * tmp;
              Zt += add;
            }
        });
    };
    tE.Stop();

    Vector<> zE(ne*nU);
    tlsqrE.Start();
    int itE = Lsqr (nv*NF*NF, ne*nU, matvecE, rmatvecE, rhsE, zE, tol, iters);
    tlsqrE.Stop();
    cout << IM(3) << "ConsistentMassesMaxwell3DRD: E side lsqr iterations " << itE << endl;

    // corrections of the H interpolants, targets T
    Matrix<> Tg(nE, NF), deltaH(nH, NF);
    Tg = 0.0;
    ParallelForRange (ne, [&] (IntRange myrange)
      {
        LocalHeap mylh = lh.Split();
        for (size_t t : myrange)
          {
            HeapReset hr(mylh);
            auto & g = geo[t]; auto & rd = refs[g.cls];
            auto dofsE = DE(t); auto dofsH = DH(t);
            FlatMatrix<> face(ndE, NF, mylh), M0(ndH, ndH, mylh), W0(ndH, ndH, mylh), Finv(ndH, ndH, mylh);
            CalcFace (rd, g, face, mylh);
            HLumped (rd, g, M0, W0, mylh);
            InvSqrtFactor (M0, Finv, mylh);
            Vec<3> x0 = 0.25 * (g.V[0] + g.V[1] + g.V[2] + g.V[3]);
            FlatMatrix<> AT(NF, NF, mylh), ATi(NF, NF, mylh), Dl(ndH, NF, mylh), hm(ndH, NF, mylh), Tl(ndE, NF, mylh);
            Center (x0, AT);
            ATi = AT; CalcInverse (ATi);
            Dl = Trans(Finv) * FlatMatrix<>(ndH, NF, &zE(t*nU));
            hm = Dl * ATi;
            for (int r = 0; r < ndH; r++)
              for (int k = 0; k < NF; k++)
                {
                  deltaH(dofsH[r], k) = hm(r,k);
                  hm(r,k) += h0g(dofsH[r], k);
                }
            Tl = Trans(rd.cref) * hm;
            Tl *= g.sgn;
            Tl -= face;
            for (int i = 0; i < ndE; i++)
              for (int k = 0; k < NF; k++) AtomicAdd (Tg(dofsE[i], k), Tl(i,k));
          }
      });

    // ---------------- E side: low rank per dual cell
    tlow.Start();
    Array<Matrix<>> uW(nv), kW(nv), uM(nv), kM(nv);
    Array<char> good(nv); good = 0;
    Array<Vec<3>> xcell(nv);
    auto applyBlocks = [&] (const Array<Matrix<>> & blocks, FlatArray<int> J, FlatMatrix<> X, FlatMatrix<> Y)
    {
      Y = 0.0;
      for (int j = 0; j < J.Size(); j++)
        {
          int c = compof[J[j]];
          if (comps[c][0] != J[j]) continue;
          FlatArray<int> cd = comps[c];
          for (int a = 0; a < cd.Size(); a++)
            for (int b = 0; b < cd.Size(); b++)
              for (int k = 0; k < X.Width(); k++)
                Y(locIn[cd[a]], k) += blocks[c](a,b) * X(locIn[cd[b]], k);
        }
    };
    ParallelFor (nv, [&] (size_t v)
      {
        FlatArray<int> J = cells[v];
        int nc = J.Size();
        if (nc == 0) return;
        LocalHeap & hl = TLHeap(); HeapReset hr(hl);
        bool bnd = bidx[v] >= 0;
        int mc = bnd ? Zb[bidx[v]].Width() : NF;
        if (mc == 0) return;
        FlatMatrix<> A(NF, NF, hl), n(nc, mc, hl), tt(nc, mc, hl);
        FlatMatrix<> Nl(nc, NF, hl);
        for (int j = 0; j < nc; j++)
          for (int k = 0; k < NF; k++) Nl(j,k) = Ng(J[j],k);
        if (!bnd)
          {
            Vec<3> xc = 0.0;
            for (int j : J) xc += pos[j];
            xc *= 1.0/nc;
            xcell[v] = xc;
            Center (xc, A);
            FlatMatrix<> Tl(nc, NF, hl);
            for (int j = 0; j < nc; j++)
              for (int k = 0; k < NF; k++) Tl(j,k) = Tg(J[j],k);
            n = Nl * A;
            tt = Tl * A;
          }
        else
          {
            FlatMatrix<> Z = Zb[bidx[v]];
            Center (vpts[v], A);
            xcell[v] = vpts[v];
            FlatMatrix<> tc(nc, NF, hl), nA(nc, NF, hl);
            tc = 0.0;
            int ninc = 0;
            for (int j : J) ninc += dofTets[j].Size();
            FlatArray<int> tl(ninc, hl);
            ninc = 0;
            for (int j : J) for (int e : dofTets[j]) tl[ninc++] = e/ndE;
            std::sort (tl.begin(), tl.end());
            int nt = std::unique (tl.begin(), tl.end()) - tl.begin();
            for (int ti = 0; ti < nt; ti++)
              {
                HeapReset hr2(hl);
                size_t t = tl[ti];
                auto & rd = refs[geo[t].cls];
                auto dofsE = DE(t); auto dofsH = DH(t);
                FlatMatrix<> hv(ndH, NF, hl), hd(ndH, NF, hl), ctv(ndE, NF, hl), hda(ndH, NF, hl);
                BoundaryPot (dofsH, vpts[v], hv);
                for (int r = 0; r < ndH; r++)
                  for (int k = 0; k < NF; k++) hd(r,k) = deltaH(dofsH[r], k);
                hda = hd * A;
                hv += hda;
                ctv = Trans(rd.cref) * hv;
                ctv *= geo[t].sgn;
                for (int i = 0; i < ndE; i++)
                  if (cell[dofsE[i]] == int(v))
                    for (int k = 0; k < NF; k++) tc(locIn[dofsE[i]], k) += ctv(i,k);
              }
            nA = Nl * A;
            n = nA * Z;
            tt = tc * Z;
          }
        FlatMatrix<> S(mc, mc, hl), ntn(mc, mc, hl), skew(mc, mc, hl), tmp(mc, mc, hl), corr(nc, mc, hl);
        S = Trans(n) * tt;
        ntn = Trans(n) * n;
        CalcInverse (ntn);
        for (int i = 0; i < mc; i++)
          for (int j = 0; j < mc; j++) skew(i,j) = 0.5*(S(i,j) - S(j,i));
        tmp = ntn * skew;
        corr = n * tmp;
        tt -= corr;
        S = Trans(n) * tt;
        for (int i = 0; i < mc; i++)
          for (int j = i+1; j < mc; j++) { double s = 0.5*(S(i,j)+S(j,i)); S(i,j) = s; S(j,i) = s; }
        {
          HeapReset hr2(hl);
          FlatMatrix<> Sc(mc, mc, hl);
          FlatMatrix<double,ColMajor> Vc(mc, mc, hl);
          FlatVector<> lam(mc, hl);
          Sc = S;
          CalcEigenSymmetric (Sc, lam, Vc);
          double mn = lam(0);
          for (int i = 1; i < mc; i++) mn = min(mn, lam(i));
          if (mn <= 0) return;
        }
        FlatMatrix<> Si(mc, mc, hl), u(nc, mc, hl), mn(nc, mc, hl);
        Si = S; CalcInverse (Si);
        applyBlocks (w0comp, J, tt, u);
        applyBlocks (m0comp, J, n, mn);
        FlatMatrix<> ttu(mc, mc, hl), nmn(mc, mc, hl), t3(mc, mc, hl);
        ttu = Trans(tt) * u;
        nmn = Trans(n) * mn;
        CalcInverse (nmn);
        auto & uw = uW[v]; auto & kw = kW[v]; auto & um = uM[v]; auto & km = kM[v];
        uw.SetSize (nc, 2*mc); um.SetSize (nc, 2*mc);
        kw.SetSize (2*mc, 2*mc); km.SetSize (2*mc, 2*mc);
        kw = 0.0; km = 0.0;
        for (int i = 0; i < nc; i++)
          for (int k = 0; k < mc; k++)
            { uw(i,k) = n(i,k); uw(i,mc+k) = u(i,k); um(i,k) = tt(i,k); um(i,mc+k) = mn(i,k); }
        tmp = ttu * Si;
        t3 = Si * tmp;
        for (int i = 0; i < mc; i++)
          for (int k = 0; k < mc; k++)
            {
              kw(i,k) = t3(i,k) + Si(i,k);
              kw(i,mc+k) = -Si(i,k); kw(mc+i,k) = -Si(i,k);
              km(i,k) = Si(i,k); km(mc+i,mc+k) = -nmn(i,k);
            }
        good[v] = 1;
      });
    tlow.Stop();

    // ---------------- H side: secant conditions
    tH.Start();
    Vector<> sc(nE);
    for (size_t i = 0; i < nE; i++) sc(i) = 1/sqrt(medg(i));
    size_t nQ = size_t(ndE)*NF;
    Array<double> Qall(ne*nQ);
    Vector<> rhsH(ne*NF*NF);
    ParallelForRange (ne, [&] (IntRange myrange)
      {
        LocalHeap mylh = lh.Split();
        for (size_t t : myrange)
          {
            HeapReset hr(mylh);
            auto & g = geo[t]; auto & rd = refs[g.cls];
            auto dofsE = DE(t); auto dofsH = DH(t);
            Vec<3> x0 = 0.25 * (g.V[0] + g.V[1] + g.V[2] + g.V[3]);
            FlatMatrix<> A(NF, NF, mylh), Ai(NF, NF, mylh);
            Center (x0, A);
            Ai = A; CalcInverse (Ai);
            FlatMatrix<> NHl(ndH, NF, mylh), CNA(ndE, NF, mylh), Us(ndE, NF, mylh), Rm(NF, NF, mylh), e0l(ndE, NF, mylh);
            for (int r = 0; r < ndH; r++)
              for (int k = 0; k < NF; k++) NHl(r,k) = NHg(dofsH[r], k);
            for (int i = 0; i < ndE; i++)
              for (int k = 0; k < NF; k++) e0l(i,k) = e0g(dofsE[i], k);
            FlatMatrix<> tmpU(ndE, NF, mylh);
            tmpU = Trans(rd.cref) * NHl;
            tmpU *= g.sgn;
            CNA = tmpU * A;
            for (int i = 0; i < ndE; i++)
              for (int k = 0; k < NF; k++) Us(i,k) = CNA(i,k) * sc(dofsE[i]);
            FlatMatrix<> Q(ndE, NF, &Qall[t*nQ]);
            QRFactorization (Us, Q);
            for (int i = 0; i < NF; i++)
              for (int j = 0; j < NF; j++) Rm(i,j) = j >= i ? Us(i,j) : 0.0;
            FlatMatrix<> S0(NF, NF, mylh), t1(NF, NF, mylh), tmpS(NF, NF, mylh), Gr(NF, NF, mylh), gm(NF, NF, mylh), r0(NF, NF, mylh);
            tmpS = Trans(CNA) * e0l;
            S0 = tmpS * A;
            gm = 0.0;
            for (int q = 0; q < nq6; q++)
              {
                Vec<3> x = PhysPoint (g, Vec<3>(ir6[q](0), ir6[q](1), ir6[q](2)));
                double w = ir6[q].Weight() * g.det;
                Vec<3> fv[NF];
                for (int k = 0; k < NF; k++) fv[k] = FieldP(k, x);
                for (int a = 0; a < NF; a++)
                  for (int b = 0; b < NF; b++) gm(a,b) += w * InnerProduct (fv[a], fv[b]);
              }
            t1 = Trans(A) * gm;
            Gr = t1 * A;
            Gr -= S0;
            r0 = Gr * Ai;
            TriangularSolve<LowerLeft> (Trans(Rm), r0);
            FlatMatrix<>(NF, NF, &rhsH(t*NF*NF)) = r0;
          }
      });

    LinOp matvecH = [&] (FlatVector<> z, FlatVector<> y)
    {
      ParallelFor (ne, [&] (size_t t)
        {
          LocalHeap & hl = TLHeap(); HeapReset hr(hl);
          FlatMatrix<> Zl(ndE, NF, hl), Y(NF, NF, &y(t*NF*NF));
          auto dofsE = DE(t);
          for (int i = 0; i < ndE; i++)
            for (int k = 0; k < NF; k++) Zl(i,k) = z(dofsE[i]*NF + k);
          FlatMatrix<> Q(ndE, NF, &Qall[t*nQ]);
          Y = Trans(Q) * Zl;
        });
    };
    LinOp rmatvecH = [&] (FlatVector<> r, FlatVector<> z)
    {
      ParallelFor (nE, [&] (size_t d)
        {
          double acc[NF];
          for (int k = 0; k < NF; k++) acc[k] = 0;
          for (int e : dofTets[d])
            {
              size_t t = e/ndE; int i = e % ndE;
              FlatMatrix<> Q(ndE, NF, &Qall[t*nQ]), R(NF, NF, &r(t*NF*NF));
              for (int a = 0; a < NF; a++)
                {
                  double qa = Q(i,a);
                  for (int k = 0; k < NF; k++) acc[k] += qa * R(a,k);
                }
            }
          for (int k = 0; k < NF; k++) z(d*NF + k) = acc[k];
        });
    };
    tH.Stop();

    Vector<> zH(nE*NF);
    tlsqrH.Start();
    int itH = Lsqr (ne*NF*NF, nE*NF, matvecH, rmatvecH, rhsH, zH, tol, iters);
    tlsqrH.Stop();
    cout << IM(3) << "ConsistentMassesMaxwell3DRD: H side lsqr iterations " << itH << endl;

    // W_H = w0 + n Si n^T - u (t^T u)^-1 u^T per element
    tHfin.Start();
    Array<Matrix<>> uWH(ne), kWH(ne), uMH(ne), kMH(ne);
    size_t nlc0 = refs[geo[0].cls].comps.Size();
    TableCreator<int> creatorHc(ne*nlc0);
    {
      size_t nlc = nlc0;
      for ( ; !creatorHc.Done(); creatorHc++)
        for (size_t t = 0; t < ne; t++)
          {
            auto & rd = refs[geo[t].cls];
            for (int c = 0; c < rd.comps.Size(); c++)
              for (int i : rd.comps[c]) creatorHc.Add (t*nlc + c, dH[t*ndH+i]);
          }
    }
    Table<int> hcomps = creatorHc.MoveTable();
    auto matW0H = make_shared<SparseMatrix<double>> (nH, nH, hcomps, hcomps, false);
    auto matM0H = make_shared<SparseMatrix<double>> (nH, nH, hcomps, hcomps, false);
    matW0H->AsVector() = 0.0; matM0H->AsVector() = 0.0;
    ParallelForRange (ne, [&] (IntRange myrange)
      {
        LocalHeap mylh = lh.Split();
        for (size_t t : myrange)
          {
            HeapReset hr(mylh);
            auto & g = geo[t]; auto & rd = refs[g.cls];
            auto dofsE = DE(t); auto dofsH = DH(t);
            Vec<3> x0 = 0.25 * (g.V[0] + g.V[1] + g.V[2] + g.V[3]);
            FlatMatrix<> A(NF, NF, mylh), M0(ndH, ndH, mylh), W0(ndH, ndH, mylh);
            Center (x0, A);
            HLumped (rd, g, M0, W0, mylh);
            size_t nlc = rd.comps.Size();
            for (int c = 0; c < rd.comps.Size(); c++)
              {
                HeapReset hr2(mylh);
                FlatArray<int> cd = rd.comps[c];
                int nc = cd.Size();
                FlatMatrix<> bw(nc, nc, mylh), bm(nc, nc, mylh);
                FlatArray<int> gd(nc, mylh);
                for (int i = 0; i < nc; i++) gd[i] = dofsH[cd[i]];
                for (int i = 0; i < nc; i++)
                  for (int j = 0; j < nc; j++) { bw(i,j) = W0(cd[i], cd[j]); bm(i,j) = M0(cd[i], cd[j]); }
                matW0H->AddElementMatrix (gd, gd, bw);
                matM0H->AddElementMatrix (gd, gd, bm);
              }
            FlatMatrix<> Rt(ndH, NF, mylh), ee(ndE, NF, mylh), n(ndH, NF, mylh), tt(ndH, NF, mylh);
            for (int i = 0; i < ndE; i++)
              for (int k = 0; k < NF; k++)
                ee(i,k) = e0g(dofsE[i], k) + zH(dofsE[i]*NF + k) * sc(dofsE[i]);
            Rt = rd.cref * ee;
            Rt *= g.sgn;
            FlatMatrix<> NHl(ndH, NF, mylh);
            for (int r = 0; r < ndH; r++)
              for (int k = 0; k < NF; k++) NHl(r,k) = NHg(dofsH[r], k);
            n = NHl * A;
            tt = Rt * A;
            FlatMatrix<> S(NF, NF, mylh), ntn(NF, NF, mylh), skew(NF, NF, mylh), tmp(NF, NF, mylh), corr(ndH, NF, mylh);
            S = Trans(n) * tt;
            ntn = Trans(n) * n;
            CalcInverse (ntn);
            for (int i = 0; i < NF; i++)
              for (int j = 0; j < NF; j++) skew(i,j) = 0.5*(S(i,j) - S(j,i));
            tmp = ntn * skew;
            corr = n * tmp;
            tt -= corr;
            S = Trans(n) * tt;
            for (int i = 0; i < NF; i++)
              for (int j = i+1; j < NF; j++) { double s = 0.5*(S(i,j)+S(j,i)); S(i,j) = s; S(j,i) = s; }
            FlatMatrix<> Si(NF, NF, mylh), u(ndH, NF, mylh), ttu(NF, NF, mylh);
            Si = S; CalcInverse (Si);
            u = W0 * tt;
            ttu = Trans(tt) * u;
            FlatMatrix<> ttuinv(NF, NF, mylh);
            ttuinv = ttu; CalcInverse (ttuinv);
            auto & uw = uWH[t]; auto & kw = kWH[t]; auto & um = uMH[t]; auto & km = kMH[t];
            uw.SetSize (ndH, 2*NF); kw.SetSize (2*NF, 2*NF); um.SetSize (ndH, 2*NF); km.SetSize (2*NF, 2*NF);
            kw = 0.0;
            for (int r = 0; r < ndH; r++)
              for (int k = 0; k < NF; k++) { uw(r,k) = n(r,k); uw(r,NF+k) = u(r,k); }
            for (int i = 0; i < NF; i++)
              for (int k = 0; k < NF; k++) { kw(i,k) = Si(i,k); kw(NF+i,NF+k) = -ttuinv(i,k); }
            // mass by Woodbury: M0 - M0 V (K^-1 + V^T M0 V)^-1 V^T M0
            FlatMatrix<> m0v(ndH, 2*NF, mylh), core(2*NF, 2*NF, mylh), kinv(2*NF, 2*NF, mylh), vm(2*NF, 2*NF, mylh);
            m0v = M0 * uw;
            kinv = 0.0;
            for (int i = 0; i < NF; i++)
              for (int k = 0; k < NF; k++) { kinv(i,k) = S(i,k); kinv(NF+i,NF+k) = -ttu(i,k); }
            vm = Trans(uw) * m0v;
            core = kinv + vm;
            CalcInverse (core);
            um = m0v;
            for (int i = 0; i < 2*NF; i++)
              for (int k = 0; k < 2*NF; k++) km(i,k) = -core(i,k);
          }
      });
    tHfin.Stop();

    // ---------------- operators
    // E
    auto matW0E = make_shared<SparseMatrix<double>> (nE, nE, comps, comps, false);
    auto matM0E = make_shared<SparseMatrix<double>> (nE, nE, comps, comps, false);
    matW0E->AsVector() = 0.0; matM0E->AsVector() = 0.0;
    for (int c = 0; c < ncomp; c++)
      {
        matW0E->AddElementMatrix (comps[c], comps[c], w0comp[c]);
        matM0E->AddElementMatrix (comps[c], comps[c], m0comp[c]);
      }
    TableCreator<int> creatorW(nv);
    for ( ; !creatorW.Done(); creatorW++)
      for (size_t v = 0; v < nv; v++)
        if (good[v]) for (int j : cells[v]) creatorW.Add (v, j);
    Table<int> cellsLR = creatorW.MoveTable();
    Table<int> cellsLR2(cellsLR);
    for (size_t v = 0; v < nv; v++)
      if (!good[v]) { uW[v].SetSize(0,0); kW[v].SetSize(0,0); uM[v].SetSize(0,0); kM[v].SetSize(0,0); }
    shared_ptr<BaseMatrix> massE = make_shared<LowRankCellMatrix> (matM0E, std::move(cellsLR2), std::move(uM), std::move(kM));
    shared_ptr<BaseMatrix> invE;
    if (!matfree)
      invE = make_shared<LowRankCellMatrix> (matW0E, std::move(cellsLR), std::move(uW), std::move(kW));
    else
      {
        // fold the field basis change B into K: [n,u] K [n,u]^T = [N,u] K' [N,u]^T, n = N B
        Array<Matrix<>> uA(nv), kA(nv);
        Array<Vec<3>> xA(nv);
        // dofs of a cell sorted by owner element (cache reuse of the element data)
        Array<Array<int>> perm(nv);
        for (size_t v = 0; v < nv; v++)
          if (good[v])
            {
              FlatArray<int> J = cells[v];
              perm[v].SetSize (J.Size());
              for (int i = 0; i < J.Size(); i++) perm[v][i] = i;
              std::sort (perm[v].begin(), perm[v].end(), [&] (int a, int b) { return ownCode[J[a]] < ownCode[J[b]]; });
            }
        TableCreator<int> creatorCode(nv), creatorCell(nv);
        for ( ; !creatorCode.Done(); creatorCode++, creatorCell++)
          for (size_t v = 0; v < nv; v++)
            if (good[v])
              for (int i : perm[v]) { creatorCode.Add (v, ownCode[cells[v][i]]); creatorCell.Add (v, cells[v][i]); }
        Table<int> codesE = creatorCode.MoveTable();
        Table<int> cellsG = creatorCell.MoveTable();
        for (size_t v = 0; v < nv; v++)
          if (good[v])
            {
              int nc = cells[v].Size();
              int mc = uW[v].Width()/2;
              Matrix<> B(NF, mc);
              B = 0.0;
              if (bidx[v] >= 0) B = Zb[bidx[v]];
              else for (int i = 0; i < NF; i++) B(i,i) = 1;
              uA[v].SetSize (nc, mc);
              for (int i = 0; i < nc; i++)
                for (int k = 0; k < mc; k++) uA[v](i,k) = uW[v](perm[v][i],mc+k);
              Matrix<> k11(mc, mc), k12(mc, mc);
              for (int i = 0; i < mc; i++)
                for (int k = 0; k < mc; k++) { k11(i,k) = kW[v](i,k); k12(i,k) = kW[v](i,mc+k); }
              Matrix<> bk12 = B * k12, tmpk = B * k11, bk11 = tmpk * Trans(B);
              kA[v].SetSize (NF+mc, NF+mc);
              kA[v] = 0.0;
              for (int i = 0; i < NF; i++)
                for (int k = 0; k < NF; k++) kA[v](i,k) = bk11(i,k);
              for (int i = 0; i < NF; i++)
                for (int k = 0; k < mc; k++) { kA[v](i,NF+k) = bk12(i,k); kA[v](NF+k,i) = bk12(i,k); }
              xA[v] = xcell[v];
            }
        invE = make_shared<GeomFreeLowRankCellMatrix> (matW0E, affE, std::move(cellsG), std::move(codesE),
                                                       std::move(xA), std::move(uA), std::move(kA));
      }

    // H
    TableCreator<int> creatorHt(ne);
    for ( ; !creatorHt.Done(); creatorHt++)
      for (size_t t = 0; t < ne; t++)
        for (int i = 0; i < ndH; i++) creatorHt.Add (t, dH[t*ndH+i]);
    Table<int> cellsH = creatorHt.MoveTable();
    Table<int> cellsH2(cellsH);
    shared_ptr<BaseMatrix> invH;
    if (!matfree)
      invH = make_shared<LowRankCellMatrix> (matW0H, std::move(cellsH), std::move(uWH), std::move(kWH));
    else
      {
        Array<Matrix<>> uA(ne), kA(ne);
        Array<Vec<3>> xA(ne);
        TableCreator<int> creatorCode(ne);
        for ( ; !creatorCode.Done(); creatorCode++)
          for (size_t t = 0; t < ne; t++)
            for (int i = 0; i < ndH; i++) creatorCode.Add (t, (t<<8) | i);
        Table<int> codesH = creatorCode.MoveTable();
        for (size_t t = 0; t < ne; t++)
          {
            uA[t].SetSize (ndH, NF);
            for (int i = 0; i < ndH; i++)
              for (int k = 0; k < NF; k++) uA[t](i,k) = uWH[t](i,NF+k);
            kA[t].SetSize (2*NF, 2*NF);
            kA[t] = kWH[t];
            xA[t] = 0.25 * (geo[t].V[0] + geo[t].V[1] + geo[t].V[2] + geo[t].V[3]);
          }
        Table<int> cellsG(cellsH);
        invH = make_shared<GeomFreeLowRankCellMatrix> (matW0H, affH, std::move(cellsG), std::move(codesH),
                                                       std::move(xA), std::move(uA), std::move(kA));
      }
    shared_ptr<BaseMatrix> massH = make_shared<LowRankCellMatrix> (matM0H, std::move(cellsH2), std::move(uMH), std::move(kMH));

    size_t nbad = 0, nbnd = 0;
    for (size_t v = 0; v < nv; v++) if (cells[v].Size() && !good[v]) nbad++;
    for (size_t v = 0; v < nv; v++) if (bidx[v] >= 0) nbnd++;
    cout << IM(3) << "ConsistentMassesMaxwell3DRD: " << nv << " dual cells (" << nbnd << " on the boundary), "
         << nbad << " left lumped" << endl;

    return { massE, invE, invH, massH };
  }

}
