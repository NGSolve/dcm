#include <comp.hpp>
#include <array>
#include "intrules.hpp"
#include "hcurldualcells.hpp"
#include "hcurlprimalcells.hpp"
#include "consistentmass.hpp"


namespace ngcomp
{

  namespace
  {
    // div-free polynomial fields up to degree deg; potentials p x xi/(k+2) (curl q = p)
    class DivFreeBasis
    {
      int deg;
      Array<Array<std::array<int,3>>> alpha;   // multi-indices per degree
      Array<Matrix<>> K;                       // monomial coefficients per degree (mono = comp*na + ia)
      Array<int> off;
    public:
      int m = 0;

      DivFreeBasis (int adeg) : deg(adeg), alpha(adeg+1), K(adeg+1), off(adeg+2)
      {
        auto indices = [] (int k)
        {
          Array<std::array<int,3>> al;
          for (int a0 = 0; a0 <= k; a0++)
            for (int a1 = 0; a0+a1 <= k; a1++) al.Append ({a0, a1, k-a0-a1});
          return al;
        };
        off[0] = 0;
        for (int k = 0; k <= deg; k++)
          {
            alpha[k] = indices(k);
            int na = alpha[k].Size(), nmono = 3*na;
            int nf;
            if (k == 0)
              {
                K[k].SetSize (3, 3);
                K[k] = 0.0;
                for (int i = 0; i < 3; i++) K[k](i,i) = 1;
                nf = 3;
              }
            else
              {
                Array<std::array<int,3>> be = indices(k-1);
                Matrix<> D(be.Size(), nmono);
                D = 0.0;
                for (int c = 0; c < nmono; c++)
                  {
                    int i = c / na;
                    auto a = alpha[k][c % na];
                    if (a[i] == 0) continue;
                    auto b = a; b[i]--;
                    for (int r = 0; r < be.Size(); r++)
                      if (be[r] == b) D(r,c) = a[i];
                  }
                Matrix<> dtd(nmono, nmono);
                dtd = Trans(D) * D;
                Vector<> lam(nmono);
                Matrix<double,ColMajor> Q(nmono, nmono);
                CalcEigenSymmetric (dtd, lam, Q);
                nf = 0;
                while (nf < nmono && lam(nf) < 1e-10) nf++;
                K[k].SetSize (nmono, nf);
                K[k] = Q.Cols(0, nf);
              }
            off[k+1] = off[k] + nf;
          }
        m = off[deg+1];
      }

      // P, Q: 3 x m
      void Eval (Vec<3> xi, FlatMatrix<> P, FlatMatrix<> Q) const
      {
        P = 0.0;
        for (int k = 0; k <= deg; k++)
          {
            int na = alpha[k].Size();
            for (int c = 0; c < 3*na; c++)
              {
                auto & a = alpha[k][c % na];
                double mv = 1;
                for (int d = 0; d < 3; d++)
                  for (int p = 0; p < a[d]; p++) mv *= xi(d);
                int i = c / na;
                for (int j = 0; j < K[k].Width(); j++) P(i, off[k]+j) += mv * K[k](c,j);
              }
            for (int j = off[k]; j < off[k+1]; j++)
              {
                Vec<3> p = P.Col(j);
                Vec<3> q = (1.0/(k+2)) * Cross (p, xi);
                Q.Col(j) = q;
              }
          }
      }
    };

    struct HsRef
    {
      int ndE = 0, ndH = 0;
      Array<std::array<int,3>> locE;
      Array<Mat<3,3>> vhatE;
      Array<double> wE;
      Array<Vec<3>> xE;
      Array<Array<int>> rowsH;
      Array<Matrix<>> sH;
      Array<double> wH;
      Array<Vec<3>> xH;
      Array<Array<int>> compsH;
      Matrix<> cref;                 // ndH x ndE
      Array<Array<std::pair<int,double>>> crefCol;   // nonzeros per E dof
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

    void CalcHsRef (const HCurlDualCells & fesE, const HCurlPrimalCells & fesH,
                    ElementId ei, HsRef & rd, LocalHeap & lh)
    {
      HeapReset hr(lh);
      auto & felE = dynamic_cast<const HCurlFiniteElement<3>&> (fesE.GetFE(ei, lh));
      auto & felH = dynamic_cast<const HCurlFiniteElement<3>&> (fesH.GetFE(ei, lh));
      int ndE = felE.GetNDof(), ndH = felH.GetNDof();
      rd.ndE = ndE; rd.ndH = ndH;

      IntegrationRule irE = std::move(fesE.GetIntegrationRules()[ET_TET]);
      IntegrationRule irH = std::move(fesH.GetIntegrationRules()[ET_TET]);
      int nqE = irE.Size(), nqH = irH.Size();
      if (3*nqE != ndE) throw Exception ("ConsistentHMassSecant: 3 dofs per E node expected");

      Matrix<> shapeE(ndE, 3), shapeH(ndH, 3), curlH(ndH, 3);
      rd.locE.SetSize(nqE); rd.vhatE.SetSize(nqE); rd.wE.SetSize(nqE); rd.xE.SetSize(nqE);
      Array<int> used(ndE); used = 0;
      for (int q = 0; q < nqE; q++)
        {
          felE.CalcShape (irE[q], shapeE);
          int cnt = 0;
          for (int i = 0; i < ndE; i++)
            if (L2Norm (shapeE.Row(i)) > 1e-10)
              {
                if (cnt == 3) throw Exception ("ConsistentHMassSecant: more than 3 dofs at an E node");
                rd.locE[q][cnt] = i;
                rd.vhatE[q].Row(cnt) = shapeE.Row(i);
                used[i]++;
                cnt++;
              }
          if (cnt != 3) throw Exception ("ConsistentHMassSecant: less than 3 dofs at an E node");
          rd.xE[q] = Vec<3> (irE[q](0), irE[q](1), irE[q](2));
          rd.wE[q] = irE[q].Weight();
        }
      for (int i = 0; i < ndE; i++)
        if (used[i] != 1) throw Exception ("ConsistentHMassSecant: E basis not nodal");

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
          for (auto & ipt : irtrig)
            {
              IntegrationPoint ip = f2el(f, ipt);
              felE.CalcShape (ip, shapeE);
              felH.CalcShape (ip, shapeH);
              for (int i = 0; i < ndE; i++)
                {
                  Vec<3> nxphi = ipt.Weight() * Cross (nu, Vec<3>(shapeE.Row(i)));
                  for (int r = 0; r < ndH; r++)
                    rd.cref(r,i) += InnerProduct (shapeH.Row(r), nxphi);
                }
            }
        }

      // H nodes: nonzero rows per point; components of the lumped mass
      rd.rowsH.SetSize(nqH); rd.sH.SetSize(nqH); rd.wH.SetSize(nqH); rd.xH.SetSize(nqH);
      Array<int> par(ndH);
      for (int i = 0; i < ndH; i++) par[i] = i;
      auto find = [&] (int i) { while (par[i] != i) i = par[i] = par[par[i]]; return i; };
      for (int q = 0; q < nqH; q++)
        {
          felH.CalcShape (irH[q], shapeH);
          for (int i = 0; i < ndH; i++)
            if (L2Norm (shapeH.Row(i)) > 1e-10) rd.rowsH[q].Append (i);
          int nr = rd.rowsH[q].Size();
          rd.sH[q].SetSize (nr, 3);
          for (int i = 0; i < nr; i++) rd.sH[q].Row(i) = shapeH.Row(rd.rowsH[q][i]);
          rd.wH[q] = irH[q].Weight();
          rd.xH[q] = Vec<3> (irH[q](0), irH[q](1), irH[q](2));
          for (int i = 1; i < nr; i++)
            {
              int ri = find(rd.rowsH[q][0]), rj = find(rd.rowsH[q][i]);
              if (ri != rj) par[ri] = rj;
            }
        }
      Array<int> compOf(ndH); compOf = -1;
      int ncomp = 0;
      for (int i = 0; i < ndH; i++)
        if (find(i) == i) compOf[i] = ncomp++;
      for (int i = 0; i < ndH; i++) compOf[i] = compOf[find(i)];
      rd.compsH.SetSize(ncomp);
      for (int i = 0; i < ndH; i++) rd.compsH[compOf[i]].Append(i);

      double cmax = 0;
      for (int r = 0; r < ndH; r++)
        for (int i = 0; i < ndE; i++) cmax = max(cmax, fabs(rd.cref(r,i)));
      rd.crefCol.SetSize(ndE);
      for (int i = 0; i < ndE; i++)
        for (int r = 0; r < ndH; r++)
          if (fabs(rd.cref(r,i)) > 1e-13*cmax) rd.crefCol[i].Append ({r, rd.cref(r,i)});
    }
  }




  namespace
  {
    // lumped H blocks of one tet: M0, W0 and nodal data P = W0 R (R: constants, then positions)
    void HsHLumped (const HsRef & rd, const TetGeo & g, const FlatArray<int> & dofsH,
                    FlatMatrix<> M0, FlatMatrix<> W0, FlatMatrix<> P,
                    SparseMatrix<double> * matM, SparseMatrix<double> * matW, LocalHeap & lh)
    {
      int ndH = rd.ndH;
      FlatMatrix<> R(ndH, 12, lh);
      M0 = 0.0; R = 0.0; W0 = 0.0;
      for (int q = 0; q < rd.sH.Size(); q++)
        {
          HeapReset hr2(lh);
          FlatArray<int> rows = rd.rowsH[q];
          int nr = rows.Size();
          FlatMatrix<> V(nr, 3, lh);
          V = rd.sH[q] * g.jinv;
          Vec<3> x = PhysPoint (g, rd.xH[q]);
          double w = rd.wH[q] * g.det;
          for (int i = 0; i < nr; i++)
            {
              for (int j = 0; j < nr; j++) M0(rows[i], rows[j]) += w * InnerProduct (V.Row(i), V.Row(j));
              for (int b = 0; b < 3; b++)
                {
                  R(rows[i], b) += w * V(i,b);
                  for (int a = 0; a < 3; a++) R(rows[i], 3+3*a+b) += w * V(i,b) * x(a);
                }
            }
        }
      for (int c = 0; c < rd.compsH.Size(); c++)
        {
          HeapReset hr2(lh);
          FlatArray<int> cd = rd.compsH[c];
          int nc = cd.Size();
          FlatMatrix<> bw(nc, nc, lh), bm(nc, nc, lh);
          FlatArray<int> gd(nc, lh);
          for (int i = 0; i < nc; i++) gd[i] = dofsH[cd[i]];
          for (int i = 0; i < nc; i++)
            for (int j = 0; j < nc; j++) bm(i,j) = M0(cd[i], cd[j]);
          bw = bm;
          CalcInverse (bw);
          for (int i = 0; i < nc; i++)
            for (int j = 0; j < nc; j++) W0(cd[i], cd[j]) = bw(i,j);
          if (matW) matW->AddElementMatrix (gd, gd, bw);
          if (matM) matM->AddElementMatrix (gd, gd, bm);
        }
      P = W0 * R;
    }

    // dual-cell secant update: W = W0 + U K U^T, M = M0 + Um Km Um^T; false if not positive
    bool SecantUpdate (FlatMatrix<> n, FlatMatrix<> tt, FlatMatrix<> M0, FlatMatrix<> W0,
                       Matrix<> & uw, Matrix<> & kw, Matrix<> & um, Matrix<> & km,
                       double & asym, double & lmin, LocalHeap & lh)
    {
      int nd = n.Height(), m = n.Width();
      FlatMatrix<> S(m, m, lh), ntn(m, m, lh), skew(m, m, lh), tmp(m, m, lh);
      FlatMatrix<> M0n(nd, m, lh), B(m, m, lh), corr(nd, m, lh);
      S = Trans(n) * tt;
      ntn = Trans(n) * n;
      CalcInverse (ntn);
      for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) skew(i,j) = 0.5*(S(i,j) - S(j,i));
      asym = L2Norm(skew) / L2Norm(S);
      tmp = ntn * skew;
      corr = n * tmp;
      tt -= corr;
      S = Trans(n) * tt;
      for (int i = 0; i < m; i++)
        for (int j = i+1; j < m; j++) { double s = 0.5*(S(i,j)+S(j,i)); S(i,j) = s; S(j,i) = s; }
      M0n = M0 * n;
      B = Trans(n) * M0n;
      try
        {
          FlatMatrix<> a2(m, m, lh), b2(m, m, lh);
          FlatMatrix<double,ColMajor> X(m, m, lh);
          FlatVector<> lam(m, lh);
          a2 = S; b2 = B;
          CalcEigenSymmetricGeneralized (a2, b2, lam, X);
          lmin = lam(0);
        }
      catch (const Exception &) { lmin = -1; }
      if (!(lmin > 0)) return false;

      FlatMatrix<> Si(m, m, lh), Bi(m, m, lh), u(nd, m, lh), tu(m, m, lh), siu(m, m, lh);
      Si = S; CalcInverse (Si);
      Bi = B; CalcInverse (Bi);
      u = W0 * tt;
      tu = Trans(tt) * u;
      tmp = tu * Si;
      siu = Si * tmp;
      uw.SetSize (nd, 2*m); kw.SetSize (2*m, 2*m); um.SetSize (nd, 2*m); km.SetSize (2*m, 2*m);
      kw = 0.0; km = 0.0;
      for (int r = 0; r < nd; r++)
        for (int k = 0; k < m; k++)
          {
            uw(r,k) = n(r,k); uw(r,m+k) = u(r,k);
            um(r,k) = tt(r,k); um(r,m+k) = M0n(r,k);
          }
      for (int i = 0; i < m; i++)
        for (int k = 0; k < m; k++)
          {
            kw(i,k) = siu(i,k) + Si(i,k);
            kw(i,m+k) = -Si(i,k);
            kw(m+i,k) = -Si(i,k);
            km(i,k) = Si(i,k);
            km(m+i,m+k) = -Bi(i,k);
          }
      return true;
    }

    // exact inverse of a block-diagonal sparse matrix, as a sparse matrix on the same blocks
    shared_ptr<SparseMatrix<double>> BlockInverseSparse (const SparseMatrix<double> & a)
    {
      size_t n = a.Height();
      Array<int> parent(n);
      for (size_t i = 0; i < n; i++) parent[i] = i;
      auto find = [&] (int i) { while (parent[i] != i) i = parent[i] = parent[parent[i]]; return i; };
      for (size_t i = 0; i < n; i++)
        for (int j : a.GetRowIndices(i))
          {
            int ri = find(i), rj = find(j);
            if (ri != rj) parent[ri] = rj;
          }
      Array<int> compnr(n); compnr = -1;
      int ncomp = 0;
      for (size_t i = 0; i < n; i++)
        if (compnr[find(i)] < 0) compnr[find(i)] = ncomp++;
      TableCreator<int> creator(ncomp);
      for ( ; !creator.Done(); creator++)
        for (size_t i = 0; i < n; i++) creator.Add (compnr[find(i)], i);
      Table<int> comps = creator.MoveTable();
      Table<int> comps2(comps);
      Array<int> loc(n);
      for (int c = 0; c < ncomp; c++)
        for (int j = 0; j < comps[c].Size(); j++) loc[comps[c][j]] = j;
      auto inv = make_shared<SparseMatrix<double>> (n, n, comps2, comps2, false);
      inv->AsVector() = 0.0;
      Array<Matrix<>> blocks(ncomp);
      ParallelFor (ncomp, [&] (size_t c)
        {
          int nc = comps[c].Size();
          blocks[c].SetSize (nc, nc);
          blocks[c] = 0.0;
          for (int i : comps[c])
            {
              auto cols = a.GetRowIndices(i);
              auto vals = a.GetRowValues(i);
              for (int k = 0; k < cols.Size(); k++) blocks[c](loc[i], loc[cols[k]]) = vals[k];
            }
          CalcInverse (blocks[c]);
        });
      for (int c = 0; c < ncomp; c++) inv->AddElementMatrix (comps[c], comps[c], blocks[c]);
      return inv;
    }

    struct SecantResult { shared_ptr<BaseMatrix> invE, massE, invH, massH; };

    SecantResult SecantMasses (shared_ptr<HCurlPrimalCells> fesH, shared_ptr<HCurlDualCells> fesE,
                               int deg, bool doE, bool nat, LocalHeap & lh)
    {
      static Timer timer("ConsistentSecant"); RegionTimer reg(timer);
      static Timer tsetup("HS - setup"), tnodal("HS - nodal E"), ttets("HS - tets"), tcells("HS - cells");

      auto ma = fesE->GetMeshAccess();
      if (ma->GetDimension() != 3) throw Exception ("ConsistentSecant: 3D only");
      if (fesE->GetOrder() != fesH->GetOrder()) throw Exception ("ConsistentSecant: orders differ");
      if (deg < 0) deg = doE ? 1 : fesH->GetOrder();
      if (deg > fesH->GetOrder() || deg > 2) throw Exception ("ConsistentSecant: deg must be <= min(order, 2)");
      size_t ne = ma->GetNE(VOL), nv = ma->GetNV(), nE = fesE->GetNDof(), nH = fesH->GetNDof();

      tsetup.Start();
      Array<TetGeo> geo(ne);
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
      Array<HsRef> refs(maxcls+1);
      Array<bool> have(maxcls+1); have = false;
      for (size_t i = 0; i < ne; i++)
        if (!have[geo[i].cls])
          {
            CalcHsRef (*fesE, *fesH, ElementId(VOL, i), refs[geo[i].cls], lh);
            have[geo[i].cls] = true;
          }
      int ndE = refs[geo[0].cls].ndE, ndH = refs[geo[0].cls].ndH;
      int nqE = ndE/3;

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
      tsetup.Stop();

      // nodal E interpolant of the unit constants, E dof positions, owner vertices (global lumped E mass)
      tnodal.Start();
      Matrix<> ncE(nE, 3), posE(nE, 3);
      Array<int> cell(nE); cell = -1;
      shared_ptr<SparseMatrix<double>> m0E, w0E;
      {
        TableCreator<int> creator(ne*nqE);
        for ( ; !creator.Done(); creator++)
          for (size_t t = 0; t < ne; t++)
            {
              auto & rd = refs[geo[t].cls];
              for (int q = 0; q < nqE; q++)
                for (int c = 0; c < 3; c++) creator.Add (t*nqE+q, dE[t*ndE+rd.locE[q][c]]);
            }
        Table<int> nodes = creator.MoveTable();
        Table<int> nodes2(nodes);
        m0E = make_shared<SparseMatrix<double>> (nE, nE, nodes2, nodes2, false);
        m0E->AsVector() = 0.0;
        Matrix<> rhs(nE, 12);
        rhs = 0.0;
        for (size_t t = 0; t < ne; t++)
          {
            auto & g = geo[t]; auto & rd = refs[g.cls];
            for (int q = 0; q < nqE; q++)
              {
                Mat<3,3> V = rd.vhatE[q] * g.jinv;
                Vec<3> x = PhysPoint (g, rd.xE[q]);
                double w = rd.wE[q] * g.det;
                Mat<3,3> blk = w * (V * Trans(V));
                FlatArray<int> gd = nodes[t*nqE+q];
                m0E->AddElementMatrix (gd, gd, FlatMatrix<>(3, 3, &blk(0,0)));
                double lam[4] = { rd.xE[q](0), rd.xE[q](1), rd.xE[q](2), 1.0 - ((rd.xE[q](0) + rd.xE[q](1)) + rd.xE[q](2)) };
                int o = 0;
                for (int j = 1; j < 4; j++) if (lam[j] > lam[o]) o = j;
                for (int i = 0; i < 3; i++)
                  {
                    cell[gd[i]] = g.vn[o];
                    for (int b = 0; b < 3; b++)
                      {
                        rhs(gd[i], b) += w * V(i,b);
                        for (int a = 0; a < 3; a++) rhs(gd[i], 3+3*a+b) += w * V(i,b) * x(a);
                      }
                  }
              }
          }
        w0E = BlockInverseSparse (*m0E);
        VVector<double> xv(nE), yv(nE);
        Matrix<> sol(nE, 12);
        for (int c = 0; c < 12; c++)
          {
            auto fx = xv.FV<double>();
            for (size_t i = 0; i < nE; i++) fx(i) = rhs(i,c);
            yv = 0.0;
            w0E->Mult (xv, yv);
            auto fy = yv.FV<double>();
            for (size_t i = 0; i < nE; i++) sol(i,c) = fy(i);
          }
        for (size_t i = 0; i < nE; i++)
          {
            double nn = 0;
            for (int b = 0; b < 3; b++) { ncE(i,b) = sol(i,b); nn += sqr(sol(i,b)); }
            for (int a = 0; a < 3; a++)
              {
                double s = 0;
                for (int b = 0; b < 3; b++) s += sol(i,3+3*a+b) * sol(i,b);
                posE(i,a) = s / nn;
              }
          }
      }
      tnodal.Stop();

      // pattern of the lumped H blocks (H dofs are element local)
      Array<size_t> hrow(ne+1);
      hrow[0] = 0;
      for (size_t t = 0; t < ne; t++) hrow[t+1] = hrow[t] + refs[geo[t].cls].compsH.Size();
      TableCreator<int> creatorHc(hrow[ne]);
      for ( ; !creatorHc.Done(); creatorHc++)
        for (size_t t = 0; t < ne; t++)
          {
            auto & rd = refs[geo[t].cls];
            for (int c = 0; c < rd.compsH.Size(); c++)
              for (int i : rd.compsH[c]) creatorHc.Add (hrow[t]+c, dH[t*ndH+i]);
          }
      Table<int> hcomps = creatorHc.MoveTable();
      auto matW0H = make_shared<SparseMatrix<double>> (nH, nH, hcomps, hcomps, false);
      auto matM0H = make_shared<SparseMatrix<double>> (nH, nH, hcomps, hcomps, false);
      matW0H->AsVector() = 0.0; matM0H->AsVector() = 0.0;

      DivFreeBasis basis(deg);
      const int m = basis.m;

      // global nodal H data and sparse lumped H blocks
      Matrix<> nHc(nH, 3), posH(nH, 3);
      ParallelForRange (ne, [&] (IntRange myrange)
        {
          LocalHeap mylh = lh.Split();
          for (size_t t : myrange)
            {
              HeapReset hr(mylh);
              auto & g = geo[t]; auto & rd = refs[g.cls];
              auto dofsH = DH(t);
              FlatMatrix<> M0(ndH, ndH, mylh), W0(ndH, ndH, mylh), P(ndH, 12, mylh);
              HsHLumped (rd, g, dofsH, M0, W0, P, matM0H.get(), matW0H.get(), mylh);
              for (int r = 0; r < ndH; r++)
                {
                  double nn = 0;
                  for (int b = 0; b < 3; b++) { nHc(dofsH[r], b) = P(r,b); nn += sqr(P(r,b)); }
                  for (int a = 0; a < 3; a++)
                    {
                      double s = 0;
                      for (int b = 0; b < 3; b++) s += P(r,3+3*a+b) * P(r,b);
                      posH(dofsH[r], a) = s / nn;
                    }
                }
            }
        });

      SecantResult res;
      double masym = 0, mins = 1e300;
      size_t nbad = 0, ntot = 0;

      if (!doE)
        {
          Array<Matrix<>> uW(ne), kW(ne), uM(ne), kM(ne);
          Array<char> good(ne); good = 0;
          Vector<> asym(ne), minS(ne);
          asym = 0.0; minS = 0.0;
          ttets.Start();
          ParallelForRange (ne, [&] (IntRange myrange)
            {
              LocalHeap mylh = lh.Split();
              for (size_t t : myrange)
                {
                  HeapReset hr(mylh);
                  auto & g = geo[t]; auto & rd = refs[g.cls];
                  auto dofsE = DE(t); auto dofsH = DH(t);
                  Vec<3> x0 = 0.25 * (g.V[0] + g.V[1] + g.V[2] + g.V[3]);
                  double hT = cbrt (g.det/6);
                  FlatMatrix<> M0(ndH, ndH, mylh), W0(ndH, ndH, mylh), P(ndH, 12, mylh);
                  HsHLumped (rd, g, dofsH, M0, W0, P, nullptr, nullptr, mylh);
                  FlatMatrix<> n(ndH, m, mylh), e(ndE, m, mylh), tt(ndH, m, mylh);
                  FlatMatrix<> Pf(3, m, mylh), Qf(3, m, mylh);
                  for (int r = 0; r < ndH; r++)
                    {
                      int h = dofsH[r];
                      Vec<3> xi;
                      for (int a = 0; a < 3; a++) xi(a) = (posH(h,a) - x0(a)) / hT;
                      basis.Eval (xi, Pf, Qf);
                      for (int j = 0; j < m; j++)
                        n(r,j) = nHc(h,0)*Pf(0,j) + nHc(h,1)*Pf(1,j) + nHc(h,2)*Pf(2,j);
                    }
                  for (int i = 0; i < ndE; i++)
                    {
                      int d = dofsE[i];
                      Vec<3> xi;
                      for (int a = 0; a < 3; a++) xi(a) = (posE(d,a) - x0(a)) / hT;
                      basis.Eval (xi, Pf, Qf);
                      for (int j = 0; j < m; j++)
                        e(i,j) = hT * (ncE(d,0)*Qf(0,j) + ncE(d,1)*Qf(1,j) + ncE(d,2)*Qf(2,j));
                    }
                  tt = rd.cref * e;
                  tt *= g.sgn;
                  good[t] = SecantUpdate (n, tt, M0, W0, uW[t], kW[t], uM[t], kM[t], asym(t), minS(t), mylh);
                }
            });
          ttets.Stop();
          for (size_t t = 0; t < ne; t++)
            {
              if (!good[t]) nbad++;
              masym = max(masym, asym(t));
              mins = min(mins, minS(t));
            }
          ntot = ne;
          TableCreator<int> creatorHt(ne);
          for ( ; !creatorHt.Done(); creatorHt++)
            for (size_t t = 0; t < ne; t++)
              if (good[t])
                for (int i = 0; i < ndH; i++) creatorHt.Add (t, dH[t*ndH+i]);
          Table<int> cellsH = creatorHt.MoveTable();
          Table<int> cellsH2(cellsH);
          res.invH = make_shared<LowRankCellMatrix> (matW0H, std::move(cellsH), std::move(uW), std::move(kW));
          res.massH = make_shared<LowRankCellMatrix> (matM0H, std::move(cellsH2), std::move(uM), std::move(kM));
        }
      else
        {
          // dual cells of the owner vertices
          Array<char> bv(nv); bv = 0;
          for (size_t i = 0; i < ma->GetNSE(); i++)
            for (auto vnr : ma->GetElement(ElementId(BND, i)).Vertices()) bv[vnr] = 1;
          TableCreator<int> creatorC(nv);
          for ( ; !creatorC.Done(); creatorC++)
            for (size_t i = 0; i < nE; i++) creatorC.Add (cell[i], i);
          Table<int> cells = creatorC.MoveTable();
          Array<int> posInCell(nE);
          for (size_t v = 0; v < nv; v++)
            for (int j = 0; j < cells[v].Size(); j++) posInCell[cells[v][j]] = j;
          // occurrences (tet, local dof) of each E dof
          TableCreator<int> creatorO(nE);
          for ( ; !creatorO.Done(); creatorO++)
            for (size_t k = 0; k < ne*ndE; k++) creatorO.Add (dE[k], k);
          Table<int> occ = creatorO.MoveTable();

          // distinct unit normals of the boundary faces at each boundary vertex
          Array<Array<Vec<3>>> bnormals(nv);
          if (nat)
            for (size_t i = 0; i < ma->GetNSE(); i++)
              {
                auto vn = ma->GetElement(ElementId(BND, i)).Vertices();
                Vec<3> p0 = ma->GetPoint<3>(vn[0]);
                Vec<3> nf = Cross (Vec<3>(ma->GetPoint<3>(vn[1]) - p0), Vec<3>(ma->GetPoint<3>(vn[2]) - p0));
                nf /= L2Norm(nf);
                for (auto vnr : vn)
                  {
                    bool dup = false;
                    for (auto & n2 : bnormals[vnr]) if (fabs(fabs(InnerProduct(nf, n2)) - 1) < 1e-8) dup = true;
                    if (!dup) bnormals[vnr].Append (nf);
                  }
              }
          Array<Matrix<>> uW(nv), kW(nv), uM(nv), kM(nv);
          Array<char> good(nv); good = 0;
          Vector<> asym(nv), minS(nv);
          asym = 0.0; minS = 0.0;
          tcells.Start();
          ParallelForRange (nv, [&] (IntRange myrange)
            {
              LocalHeap mylh = lh.Split();
              for (size_t v : myrange)
                {
                  FlatArray<int> J = cells[v];
                  int nJ = J.Size();
                  if (nJ == 0 || (bv[v] && !nat)) continue;
                  HeapReset hr(mylh);
                  Vec<3> x0 = ma->GetPoint<3>(v);
                  Vec<3> lo = 1e300, hi = -1e300;
                  for (int d : J)
                    for (int a = 0; a < 3; a++) { lo(a) = min(lo(a), posE(d,a)); hi(a) = max(hi(a), posE(d,a)); }
                  double hD = cbrt (max ((hi(0)-lo(0))*(hi(1)-lo(1))*(hi(2)-lo(2)), 1e-30));
                  FlatMatrix<> n(nJ, m, mylh), tt(nJ, m, mylh), Pf(3, m, mylh), Qf(3, m, mylh);
                  tt = 0.0;
                  for (int i = 0; i < nJ; i++)
                    {
                      int d = J[i];
                      Vec<3> xi;
                      for (int a = 0; a < 3; a++) xi(a) = (posE(d,a) - x0(a)) / hD;
                      basis.Eval (xi, Pf, Qf);
                      for (int j = 0; j < m; j++)
                        n(i,j) = ncE(d,0)*Pf(0,j) + ncE(d,1)*Pf(1,j) + ncE(d,2)*Pf(2,j);
                      for (int k : occ[d])
                        {
                          size_t t = k / ndE; int li = k % ndE;
                          auto & g = geo[t]; auto & rd = refs[g.cls];
                          for (auto & [r, cv] : rd.crefCol[li])
                            {
                              int h = dH[t*ndH+r];
                              Vec<3> xh;
                              for (int a = 0; a < 3; a++) xh(a) = (posH(h,a) - x0(a)) / hD;
                              basis.Eval (xh, Pf, Qf);
                              for (int j = 0; j < m; j++)
                                tt(i,j) += g.sgn * cv * hD * (nHc(h,0)*Qf(0,j) + nHc(h,1)*Qf(1,j) + nHc(h,2)*Qf(2,j));
                            }
                        }
                    }
                  int mr = m;
                  FlatMatrix<> Z(m, m, mylh);
                  if (bv[v])
                    {
                      // fields with p.n = 0 on all boundary planes through v
                      FlatMatrix<> A(m, m, mylh);
                      A = 0.0;
                      double ss[4] = { -1, 0, 1, 0.5 }, tt2[4] = { -1, 0, 1, 0.3 };
                      for (auto & nf : bnormals[v])
                        {
                          Vec<3> a0 = 0.0; a0(fabs(nf(0)) < 0.9 ? 0 : 1) = 1;
                          Vec<3> t1 = a0 - InnerProduct(a0, nf) * nf;
                          t1 /= L2Norm(t1);
                          Vec<3> t2 = Cross (nf, t1);
                          for (int ia = 0; ia < 4; ia++)
                            for (int ib = 0; ib < 4; ib++)
                              {
                                basis.Eval (ss[ia]*t1 + tt2[ib]*t2, Pf, Qf);
                                FlatVector<> row(m, mylh);
                                for (int j = 0; j < m; j++) row(j) = nf(0)*Pf(0,j) + nf(1)*Pf(1,j) + nf(2)*Pf(2,j);
                                for (int j = 0; j < m; j++)
                                  for (int k = 0; k < m; k++) A(j,k) += row(j)*row(k);
                              }
                        }
                      FlatVector<> lam(m, mylh);
                      FlatMatrix<double,ColMajor> Qe(m, m, mylh);
                      CalcEigenSymmetric (A, lam, Qe);
                      mr = 0;
                      while (mr < m && lam(mr) <= 1e-12 * lam(m-1)) mr++;
                      if (mr == 0) continue;
                      for (int j = 0; j < m; j++)
                        for (int k = 0; k < mr; k++) Z(j,k) = Qe(j,k);
                    }
                  FlatMatrix<> nu(nJ, mr, mylh), tu(nJ, mr, mylh);
                  if (bv[v]) { nu = n * Z.Cols(0, mr); tu = tt * Z.Cols(0, mr); }
                  else { nu = n; tu = tt; }
                  FlatMatrix<> M0(nJ, nJ, mylh), W0(nJ, nJ, mylh);
                  M0 = 0.0; W0 = 0.0;
                  for (int i = 0; i < nJ; i++)
                    {
                      auto cols = m0E->GetRowIndices(J[i]);
                      auto vals = m0E->GetRowValues(J[i]);
                      for (int k = 0; k < cols.Size(); k++)
                        if (cell[cols[k]] == int(v)) M0(i, posInCell[cols[k]]) = vals[k];
                      auto wcols = w0E->GetRowIndices(J[i]);
                      auto wvals = w0E->GetRowValues(J[i]);
                      for (int k = 0; k < wcols.Size(); k++)
                        if (cell[wcols[k]] == int(v)) W0(i, posInCell[wcols[k]]) = wvals[k];
                    }
                  good[v] = SecantUpdate (nu, tu, M0, W0, uW[v], kW[v], uM[v], kM[v], asym(v), minS(v), mylh);
                }
            });
          tcells.Stop();
          for (size_t v = 0; v < nv; v++)
            if (cells[v].Size() && (nat || !bv[v]))
              {
                ntot++;
                if (!good[v]) nbad++;
                masym = max(masym, asym(v));
                mins = min(mins, minS(v));
              }
          TableCreator<int> creatorG(nv);
          for ( ; !creatorG.Done(); creatorG++)
            for (size_t v = 0; v < nv; v++)
              if (good[v]) for (int d : cells[v]) creatorG.Add (v, d);
          Table<int> cellsG = creatorG.MoveTable();
          Table<int> cellsG2(cellsG);
          res.invE = make_shared<LowRankCellMatrix> (w0E, std::move(cellsG), std::move(uW), std::move(kW));
          res.massE = make_shared<LowRankCellMatrix> (m0E, std::move(cellsG2), std::move(uM), std::move(kM));
        }
      cout << IM(3) << "ConsistentSecant " << (doE ? "E" : "H") << ": deg " << deg << ", " << m << " fields, "
           << nbad << " of " << ntot << " cells left lumped (plus boundary), max asym " << masym << ", min eig " << mins << endl;
      return res;
    }
  }

  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentHMassSecant (shared_ptr<HCurlPrimalCells> fesH, shared_ptr<HCurlDualCells> fesE,
                         int deg, LocalHeap & lh)
  {
    auto r = SecantMasses (fesH, fesE, deg, false, false, lh);
    return { r.invH, r.massH };
  }

  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentEMassSecant (shared_ptr<HCurlPrimalCells> fesH, shared_ptr<HCurlDualCells> fesE,
                         int deg, bool nat, LocalHeap & lh)
  {
    auto r = SecantMasses (fesH, fesE, deg, true, nat, lh);
    return { r.invE, r.massE };
  }

}
