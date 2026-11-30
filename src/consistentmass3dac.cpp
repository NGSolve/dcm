#include <comp.hpp>
#include "intrules.hpp"
#include "hdivdualcells.hpp"
#include "h1primalcells.hpp"
#include "consistentmass.hpp"


namespace ngcomp
{

  namespace
  {
    double IPow (double x, int n)
    {
      double r = 1;
      for (int i = 0; i < n; i++) r *= x;
      return r;
    }

    double Binom (int n, int k)
    {
      double r = 1;
      for (int i = 1; i <= k; i++) r *= double(n-k+i)/i;
      return r;
    }

    // eigenvectors in the columns of v
    void SymEigCols (const Matrix<> & a, Vector<> & lam, Matrix<> & v)
    {
      int n = a.Height();
      Matrix<> acopy = a, ev(n,n);
      lam.SetSize(n); v.SetSize(n,n);
      LapackEigenValuesSymmetric (acopy, lam, ev);
      Vector<> vr(n), vc(n);
      vr = ev.Row(n-1); vc = ev.Col(n-1);
      double errr = L2Norm (Vector<>(a*vr - lam(n-1)*vr));
      double errc = L2Norm (Vector<>(a*vc - lam(n-1)*vc));
      if (errr <= errc) v = Trans(ev); else v = ev;
    }

    Matrix<> Rows (const Matrix<> & mat, FlatArray<int> ind)
    {
      Matrix<> res(ind.Size(), mat.Width());
      for (int i = 0; i < ind.Size(); i++) res.Row(i) = mat.Row(ind[i]);
      return res;
    }


    // lumped inverse plus a low-rank term U K U^T on every dual cell
    class LowRankCellInverse : public BaseMatrix
    {
      shared_ptr<SparseMatrix<double>> w0;
      Table<int> cells;
      Array<Matrix<>> umat, kmat;
    public:
      LowRankCellInverse (shared_ptr<SparseMatrix<double>> aw0, Table<int> && acells,
                          Array<Matrix<>> && aumat, Array<Matrix<>> && akmat)
        : w0(aw0), cells(std::move(acells)), umat(std::move(aumat)), kmat(std::move(akmat)) { }

      bool IsComplex() const override { return false; }
      int VHeight() const override { return w0->VHeight(); }
      int VWidth() const override { return w0->VWidth(); }
      AutoVector CreateRowVector () const override { return w0->CreateRowVector(); }
      AutoVector CreateColVector () const override { return w0->CreateColVector(); }
      VecFormat RowFormat () const override { return w0->RowFormat(); }
      VecFormat ColFormat () const override { return w0->ColFormat(); }

      void MultAdd (double s, const BaseVector & x, BaseVector & y) const override
      {
        static Timer t("LowRankCellInverse::MultAdd"); RegionTimer reg(t);
        w0->MultAdd (s, x, y);
        auto fx = x.FV<double>();
        auto fy = y.FV<double>();
        ParallelFor (cells.Size(), [&] (size_t c)
                     {
                       FlatArray<int> J = cells[c];
                       if (J.Size() == 0) return;
                       auto & u = umat[c];
                       Vector<> xl(J.Size()), cl(u.Width());
                       for (int j = 0; j < J.Size(); j++) xl(j) = fx(J[j]);
                       cl = Trans(u) * xl;
                       Vector<> dl = kmat[c] * cl;
                       xl = u * dl;
                       for (int j = 0; j < J.Size(); j++) fy(J[j]) += s * xl(j);
                     }, TasksPerThread(4));
      }

      void MultTransAdd (double s, const BaseVector & x, BaseVector & y) const override
      { MultAdd (s, x, y); }
    };
  }


  /*
    3D acoustics, v in HDivDualCells (alt shapes), p in H1PrimalCells, same order:
    inverse mass of v (lumped blocks + low rank per dual cell), inverse mass and mass of p (block per element),
    consistent with the weak gradient for gradient fields up to degree = order
  */
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMassesAcoustic3D (shared_ptr<HDivDualCells> fesV, shared_ptr<H1PrimalCells> fesP,
                              bool dense, LocalHeap & lh)
  {
    static Timer timer("ConsistentMassesAcoustic3D"); RegionTimer reg(timer);
    auto ma = fesV->GetMeshAccess();
    if (ma->GetDimension() != 3) throw Exception("ConsistentMassesAcoustic3D: 3D only");
    if (fesV->GetOrder() != fesP->GetOrder()) throw Exception("ConsistentMassesAcoustic3D: equal orders expected");
    int deg = fesV->GetOrder();

    // potentials: monomials of degree 1..deg+1 (centred at the mesh), fields: their gradients
    Array<IVec<3>> ms;
    for (int s = 1; s <= deg+1; s++)
      for (int a0 = 0; a0 <= s; a0++)
        for (int a1 = 0; a1 <= s; a1++)
          for (int a2 = 0; a2 <= s; a2++)
            if (a0+a1+a2 == s) ms.Append (IVec<3>(a0,a1,a2));
    int m = ms.Size();
    auto idx = [&] (int b0, int b1, int b2)
    {
      for (int k = 0; k < m; k++)
        if (ms[k][0] == b0 && ms[k][1] == b1 && ms[k][2] == b2) return k;
      throw Exception("ConsistentMassesAcoustic3D: monomial not found");
    };
    auto mdeg = [&] (int k) { return ms[k][0]+ms[k][1]+ms[k][2]; };
    Array<int> top;
    for (int k = 0; k < m; k++)
      if (mdeg(k) == deg+1) top.Append(k);
    int nf = top.Size();

    size_t nV = fesV->GetNDof(), nP = fesP->GetNDof(), ne = ma->GetNE(VOL), nv = ma->GetNV();
    Vec<3> xm = 0.0;
    for (size_t v = 0; v < nv; v++) xm += ma->GetPoint<3>(v);
    xm *= 1.0/nv;

    auto qval = [&] (int k, Vec<3> x)
    { return IPow(x(0), ms[k][0]) * IPow(x(1), ms[k][1]) * IPow(x(2), ms[k][2]); };
    auto pval = [&] (int k, Vec<3> x)
    {
      Vec<3> g = 0.0;
      for (int i = 0; i < 3; i++)
        if (ms[k][i])
          {
            IVec<3> b = ms[k]; b[i]--;
            g(i) = ms[k][i] * IPow(x(0), b[0]) * IPow(x(1), b[1]) * IPow(x(2), b[2]);
          }
      return g;
    };
    auto center = [&] (Vec<3> x0)      // centred monomials in terms of the global ones (constants dropped)
    {
      Matrix<> A(m,m); A = 0.0;
      for (int k = 0; k < m; k++)
        {
          IVec<3> a = ms[k];
          for (int b0 = 0; b0 <= a[0]; b0++)
            for (int b1 = 0; b1 <= a[1]; b1++)
              for (int b2 = 0; b2 <= a[2]; b2++)
                if (b0+b1+b2 > 0)
                  A(idx(b0,b1,b2), k) += Binom(a[0],b0)*IPow(-x0(0), a[0]-b0)
                    * Binom(a[1],b1)*IPow(-x0(1), a[1]-b1) * Binom(a[2],b2)*IPow(-x0(2), a[2]-b2);
        }
      return A;
    };

    IntegrationRule irV = std::move(fesV->GetIntegrationRules()[ET_TET]);
    IntegrationRule irP = std::move(fesP->GetIntegrationRules()[ET_TET]);
    auto irs = ngcomp::GetIntegrationRules(2*deg+6);
    const IntegrationRule & irvol = irs[ET_TET];
    const IntegrationRule & irtrig = irs[ET_TRIG];

    // nodal interpolants, node positions, dual cell of every dof, lumped masses
    Matrix<> N(nV, m), h0(nP, m), T(nV, m), hmod(nP, m);
    Vector<> hone(nP), mp0(nP);
    Array<int> cell(nV);
    Array<Vec<3>> pos(nV);
    N = 0.0; h0 = 0.0; T = 0.0; hmod = 0.0; hone = 0.0; mp0 = 0.0; cell = -1;
    struct NodeBlock { int d[3]; Mat<3,3> mass; };
    Array<NodeBlock> nodeblocks;

    Array<DofId> dofsV, dofsP;
    for (size_t elnr = 0; elnr < ne; elnr++)
      {
        HeapReset hr(lh);
        ElementId ei(VOL, elnr);
        auto & felV = dynamic_cast<const HDivCellFiniteElement<3>&> (fesV->GetFE(ei, lh));
        auto & felP = dynamic_cast<const ScalarFiniteElement<3>&> (fesP->GetFE(ei, lh));
        auto & trafo = ma->GetTrafo (ei, lh);
        fesV->GetDofNrs (ei, dofsV); fesP->GetDofNrs (ei, dofsP);
        auto vnums = ma->GetElement(ei).Vertices();
        int ndV = felV.GetNDof(), ndP = felP.GetNDof();
        Matrix<> shapeV(ndV, 3); Vector<> shapeP(ndP);

        for (auto & ip : irV)
          {
            MappedIntegrationPoint<3,3> mip(ip, trafo);
            Mat<3,3> piola = 1.0/mip.GetJacobiDet() * mip.GetJacobian();
            double w = ip.Weight() * fabs(mip.GetJacobiDet());
            Vec<3> x = mip.GetPoint() - xm;
            felV.CalcAltShape (ip, shapeV);
            int act[3], cnt = 0;
            for (int i = 0; i < ndV; i++)
              if (L2Norm(shapeV.Row(i)) > 1e-10)
                {
                  if (cnt == 3) throw Exception("ConsistentMassesAcoustic3D: more than 3 dofs at a node");
                  act[cnt++] = i;
                }
            if (cnt != 3) throw Exception("ConsistentMassesAcoustic3D: less than 3 dofs at a node");
            Mat<3,3> phi;      // rows: mapped shapes
            for (int j = 0; j < 3; j++) phi.Row(j) = piola * Vec<3>(shapeV.Row(act[j]));
            Mat<3,3> phitinv = Inv(Trans(phi));
            for (int k = 0; k < m; k++)
              {
                Vec<3> c = phitinv * pval(k, x);
                for (int j = 0; j < 3; j++) N(dofsV[act[j]], k) = c(j);
              }
            double lam[4] = { ip(0), ip(1), ip(2), 1-ip(0)-ip(1)-ip(2) };
            int own = 0;
            for (int j = 1; j < 4; j++) if (lam[j] > lam[own]) own = j;
            NodeBlock nb;
            for (int j = 0; j < 3; j++)
              { pos[dofsV[act[j]]] = x; cell[dofsV[act[j]]] = vnums[own]; nb.d[j] = dofsV[act[j]]; }
            nb.mass = w * phi * Trans(phi);
            nodeblocks.Append (nb);
          }

        for (auto & ip : irP)
          {
            MappedIntegrationPoint<3,3> mip(ip, trafo);
            double w = ip.Weight() * fabs(mip.GetJacobiDet());
            Vec<3> x = mip.GetPoint() - xm;
            felP.CalcShape (ip, shapeP);
            for (int r = 0; r < ndP; r++)
              if (fabs(shapeP(r)) > 1e-10)
                {
                  for (int k = 0; k < m; k++) h0(dofsP[r], k) = qval(k, x) / shapeP(r);
                  hone(dofsP[r]) = 1.0/shapeP(r);
                  mp0(dofsP[r]) += w * sqr(shapeP(r));
                }
          }
      }

    // dual cells
    TableCreator<int> creator(nv);
    for ( ; !creator.Done(); creator++)
      for (size_t i = 0; i < nV; i++)
        if (cell[i] >= 0) creator.Add (cell[i], i);
    Table<int> cells = creator.MoveTable();
    Array<int> loc(nV); loc = -1;
    for (size_t v = 0; v < nv; v++)
      for (int j = 0; j < cells[v].Size(); j++) loc[cells[v][j]] = j;

    // blocks of the lumped mass of v: connected components of the node blocks
    Array<int> comp(nV);
    for (size_t i = 0; i < nV; i++) comp[i] = i;
    auto find = [&] (int i) { while (comp[i] != i) { comp[i] = comp[comp[i]]; i = comp[i]; } return i; };
    for (auto & nb : nodeblocks)
      for (int j = 1; j < 3; j++)
        {
          int a = find(nb.d[0]), b = find(nb.d[j]);
          if (a != b) comp[max(a,b)] = min(a,b);
        }
    Array<int> compnr(nV); compnr = -1;
    int ncomp = 0;
    for (size_t i = 0; i < nV; i++)
      if (cell[i] >= 0 && find(i) == int(i)) compnr[i] = ncomp++;
    TableCreator<int> creatorc(ncomp);
    for ( ; !creatorc.Done(); creatorc++)
      for (size_t i = 0; i < nV; i++)
        if (cell[i] >= 0) creatorc.Add (compnr[find(i)], i);
    Table<int> comps = creatorc.MoveTable();
    Array<int> locc(nV); locc = -1;
    for (int c = 0; c < ncomp; c++)
      for (int j = 0; j < comps[c].Size(); j++) locc[comps[c][j]] = j;
    Array<Matrix<>> w0comp(ncomp);
    for (int c = 0; c < ncomp; c++) { w0comp[c].SetSize(comps[c].Size(), comps[c].Size()); w0comp[c] = 0.0; }
    for (auto & nb : nodeblocks)
      {
        auto & mc = w0comp[compnr[find(nb.d[0])]];
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) mc(locc[nb.d[i]], locc[nb.d[j]]) += nb.mass(i,j);
      }
    for (int c = 0; c < ncomp; c++) CalcInverse (w0comp[c]);
    Array<int> compof(nV); compof = -1;
    for (size_t i = 0; i < nV; i++)
      if (cell[i] >= 0) compof[i] = compnr[find(i)];

    // element table of p for the block matrices
    TableCreator<int> creatorP(ne);
    for ( ; !creatorP.Done(); creatorP++)
      for (size_t elnr = 0; elnr < ne; elnr++)
        {
          fesP->GetDofNrs (ElementId(VOL,elnr), dofsP);
          for (auto d : dofsP) creatorP.Add (elnr, d);
        }
    Table<int> elsP = creatorP.MoveTable();
    auto matM = make_shared<SparseMatrix<double>> (nP, nP, elsP, elsP, false);
    auto matMinv = make_shared<SparseMatrix<double>> (nP, nP, elsP, elsP, false);
    matM->AsVector() = 0.0; matMinv->AsVector() = 0.0;

    // per element: adjusted interpolants of the top-degree potentials, targets, mass of p
    Facet2ElementTrafo f2el(ET_TET);
    Array<IVec<2>> pairs;
    for (int a = 0; a < m; a++) for (int b = a+1; b < m; b++) pairs.Append (IVec<2>(a,b));
    Array<int> fpos(m); fpos = -1;
    for (int j = 0; j < nf; j++) fpos[top[j]] = j;

    Array<Matrix<>> telall(ne);
    ParallelForRange (ne, [&] (IntRange myrange)
    {
    LocalHeap mylh = lh.Split();
    Array<DofId> dofsV, dofsP;
    for (size_t elnr : myrange)
      {
        HeapReset hr(mylh);
        ElementId ei(VOL, elnr);
        auto & felV = dynamic_cast<const HDivCellFiniteElement<3>&> (fesV->GetFE(ei, mylh));
        auto & felP = dynamic_cast<const ScalarFiniteElement<3>&> (fesP->GetFE(ei, mylh));
        auto & trafo = ma->GetTrafo (ei, mylh);
        fesV->GetDofNrs (ei, dofsV); fesP->GetDofNrs (ei, dofsP);
        auto vnums = ma->GetElement(ei).Vertices();
        int ndV = felV.GetNDof(), nh = felP.GetNDof();
        Matrix<> shapeV(ndV, 3), dshapeP(nh, 3); Vector<> shapeP(nh);
        Array<int> dV(ndV), dP(nh);
        for (int i = 0; i < ndV; i++) dV[i] = dofsV[i];
        for (int i = 0; i < nh; i++) dP[i] = dofsP[i];

        // sub-cell of every local dof
        Array<int> own(ndV); own = -1;
        for (auto & ip : irV)
          {
            felV.CalcAltShape (ip, shapeV);
            double lam[4] = { ip(0), ip(1), ip(2), 1-ip(0)-ip(1)-ip(2) };
            int o = 0;
            for (int j = 1; j < 4; j++) if (lam[j] > lam[o]) o = j;
            for (int i = 0; i < ndV; i++)
              if (L2Norm(shapeV.Row(i)) > 1e-10) own[i] = o;
          }

        // weak gradient (geometry-free up to the orientation), exact face terms, exact Gram matrices
        Matrix<> CT(nh, ndV), face(ndV, m), GF(m, m), GP(m+1, m+1);
        CT = 0.0; face = 0.0; GF = 0.0; GP = 0.0;
        double vol = 0, sgn = 1;
        for (auto & ip : irvol)
          {
            MappedIntegrationPoint<3,3> mip(ip, trafo);
            sgn = mip.GetJacobiDet() > 0 ? 1 : -1;
            double w = ip.Weight() * fabs(mip.GetJacobiDet());
            Vec<3> x = mip.GetPoint() - xm;
            vol += w;
            felV.CalcAltShape (ip, shapeV);
            felP.CalcDShape (ip, dshapeP);
            CT += (sgn * ip.Weight()) * dshapeP * Trans(shapeV);
            Vector<> q1(m+1); Matrix<> pv(m, 3);
            q1(0) = 1;
            for (int k = 0; k < m; k++) { q1(k+1) = qval(k, x); pv.Row(k) = pval(k, x); }
            GF += w * pv * Trans(pv);
            GP += w * q1 * Trans(q1);
          }
        for (int f = 0; f < 4; f++)
          {
            auto pnt = [&] (double s, double t)
            {
              IntegrationPoint ipv = f2el(f, IntegrationPoint(s,t,0,0));
              return Vec<3> (ipv(0), ipv(1), ipv(2));
            };
            Vec<3> p0 = pnt(0,0);
            Vec<3> nu = Cross (Vec<3>(pnt(1,0)-p0), Vec<3>(pnt(0,1)-p0));
            if (InnerProduct (nu, Vec<3>(p0-Vec<3>(0.25,0.25,0.25))) < 0) nu *= -1;     // outward
            for (auto & ipf : irtrig)
              {
                IntegrationPoint ip = f2el(f, ipf);
                MappedIntegrationPoint<3,3> mip(ip, trafo);
                Vec<3> x = mip.GetPoint() - xm;
                felV.CalcAltShape (ip, shapeV);
                felP.CalcShape (ip, shapeP);
                for (int i = 0; i < ndV; i++)
                  {
                    double vn = sgn * ipf.Weight() * InnerProduct (Vec<3>(shapeV.Row(i)), nu);
                    for (int r = 0; r < nh; r++) CT(r,i) -= vn * shapeP(r);
                    for (int k = 0; k < m; k++) face(i,k) -= vn * qval(k, x);
                  }
              }
          }

        Vec<3> x0 = 0.0;
        for (int j = 0; j < 4; j++) x0 += ma->GetPoint<3>(vnums[j]) - xm;
        x0 *= 0.25;
        double hT = cbrt(6*vol);

        Matrix<> A = center(x0);
        for (int k = 0; k < m; k++) A.Col(k) *= IPow(1/hT, mdeg(k)-1);
        Matrix<> NT = Rows(N, dV) * A, hc = Rows(h0, dP) * A, faceA = face * A;
        Matrix<> G = Trans(A) * GF * A;

        Array<Matrix<>> P(4), S0(4);
        for (int v = 0; v < 4; v++)
          {
            Array<int> qd;
            for (int i = 0; i < ndV; i++) if (own[i] == v) qd.Append(i);
            Matrix<> CTq(nh, qd.Size());
            for (int j = 0; j < qd.Size(); j++) CTq.Col(j) = CT.Col(qd[j]);
            Matrix<> NTq = Rows(NT, qd), faceq = Rows(faceA, qd);
            P[v] = CTq * NTq;
            S0[v] = Trans(NTq) * (Trans(CTq) * hc - faceq);
          }

        int nrows = 4*pairs.Size() + m*(m+1)/2, nu_ = nh*nf;
        Matrix<> Am(nrows, nu_); Vector<> bb(nrows);
        Am = 0.0; bb = 0.0;
        int row = 0;
        for (int v = 0; v < 4; v++)          // symmetry on every sub-cell
          for (auto pr : pairs)
            {
              int a = pr[0], b = pr[1];
              if (fpos[b] >= 0) for (int r = 0; r < nh; r++) Am(row, r*nf+fpos[b]) += P[v](r,a);
              if (fpos[a] >= 0) for (int r = 0; r < nh; r++) Am(row, r*nf+fpos[a]) -= P[v](r,b);
              bb(row) = -(S0[v](a,b) - S0[v](b,a));
              row++;
            }
        for (int a = 0; a < m; a++)          // exact norms on the element
          for (int b = a; b < m; b++)
            {
              double tot = 0;
              for (int v = 0; v < 4; v++)
                {
                  if (fpos[b] >= 0) for (int r = 0; r < nh; r++) Am(row, r*nf+fpos[b]) += 0.5*P[v](r,a);
                  if (fpos[a] >= 0) for (int r = 0; r < nh; r++) Am(row, r*nf+fpos[a]) += 0.5*P[v](r,b);
                  tot += 0.5*(S0[v](a,b) + S0[v](b,a));
                }
              bb(row) = G(a,b) - tot;
              row++;
            }
        Am *= hT/vol; bb *= 1/vol;

        // least-norm least-squares solution
        Matrix<> ata = Trans(Am) * Am, evec;
        Vector<> g = Trans(Am) * bb, lam, z(nu_);
        SymEigCols (ata, lam, evec);
        double lmax = 0;
        for (int i = 0; i < nu_; i++) lmax = max(lmax, lam(i));
        z = 0.0;
        for (int i = 0; i < nu_; i++)
          if (lam(i) > 1e-12*lmax)
            z += (InnerProduct(evec.Col(i), g) / lam(i)) * evec.Col(i);

        Matrix<> delta(nh, m); delta = 0.0;
        for (int r = 0; r < nh; r++)
          for (int j = 0; j < nf; j++) delta(r, top[j]) = hT * z(r*nf+j);

        Matrix<> Ai = A; CalcInverse (Ai);
        Matrix<> hadj = hc + delta;
        Matrix<> hm = hadj * Ai;
        for (int r = 0; r < nh; r++) hmod.Row(dP[r]) = hm.Row(r);
        Matrix<> Tel = (Trans(CT) * hadj - faceA) * Ai;
        telall[elnr] = std::move(Tel);

        // mass of p: exact on the (adjusted) interpolants of the polynomials, lumped on the rest
        Matrix<> Ac(m+1, m+1); Ac = 0.0;
        Ac(0,0) = 1;
        Matrix<> Ac0 = center(x0);
        for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) Ac(i+1, j+1) = Ac0(i,j);
        for (int k = 0; k < m; k++)
          Ac(0, k+1) = IPow(-x0(0), ms[k][0]) * IPow(-x0(1), ms[k][1]) * IPow(-x0(2), ms[k][2]);
        Matrix<> NH(nh, m+1);
        for (int r = 0; r < nh; r++)
          {
            NH(r,0) = hone(dP[r]);
            for (int k = 0; k < m; k++) NH(r,k+1) = hm(r,k);
          }
        Matrix<> nmat = NH * Ac, gr = Trans(Ac) * GP * Ac, Q;
        Vector<> glam;
        SymEigCols (gr, glam, Q);
        for (int k = 0; k <= m; k++) Q.Col(k) *= 1/sqrt(glam(k));
        nmat = Matrix<>(nmat * Q);
        Matrix<> M0(nh, nh); M0 = 0.0;
        for (int r = 0; r < nh; r++) M0(r,r) = mp0(dP[r]);
        Matrix<> ntm = Trans(nmat) * M0, nmn = ntm * nmat;
        CalcInverse (nmn);
        Matrix<> Amass = nmn * ntm;                      // (m+1) x nh
        Matrix<> Pc = Identity(nh) - nmat * Amass;
        Matrix<> MT = Trans(Amass) * Amass + Trans(Pc) * M0 * Pc;
        Matrix<> MTinv = MT; CalcInverse (MTinv);
        matM->AddElementMatrix (dP, dP, MT);
        matMinv->AddElementMatrix (dP, dP, MTinv);
      }
    });
    for (size_t elnr = 0; elnr < ne; elnr++)
      {
        fesV->GetDofNrs (ElementId(VOL,elnr), dofsV);
        for (int i = 0; i < dofsV.Size(); i++) T.Row(dofsV[i]) += telall[elnr].Row(i);
      }
    telall.SetSize(0);

    // lumped inverse of v as sparse matrix
    auto matW0 = make_shared<SparseMatrix<double>> (nV, nV, comps, comps, false);
    matW0->AsVector() = 0.0;
    for (int c = 0; c < ncomp; c++) matW0->AddElementMatrix (comps[c], comps[c], w0comp[c]);

    // inverse mass of v: secant update of the lumped inverse on every dual cell, W t = n
    Array<Matrix<>> umat(nv), kmat(nv);
    shared_ptr<SparseMatrix<double>> matW;
    if (dense)
      {
        matW = make_shared<SparseMatrix<double>> (nV, nV, cells, cells, false);
        matW->AsVector() = 0.0;
      }
    ParallelFor (nv, [&] (size_t v)
      {
        FlatArray<int> J = cells[v];
        int nc = J.Size();
        if (nc == 0) return;
        Vec<3> xc = 0.0, pmin = pos[J[0]], pmax = pos[J[0]];
        for (int j : J)
          {
            xc += pos[j];
            for (int i = 0; i < 3; i++) { pmin(i) = min(pmin(i), pos[j](i)); pmax(i) = max(pmax(i), pos[j](i)); }
          }
        xc *= 1.0/nc;
        double hD = cbrt((pmax(0)-pmin(0))*(pmax(1)-pmin(1))*(pmax(2)-pmin(2)) + 1e-300);
        Matrix<> A = center(xc);
        for (int k = 0; k < m; k++) A.Col(k) *= IPow(1/hD, mdeg(k)-1);
        Matrix<> n = Rows(N, J) * A, tt = Rows(T, J) * A;
        Matrix<> S = Trans(n) * tt, ntn = Trans(n) * n;
        CalcInverse (ntn);
        Matrix<> skew = 0.5 * (S - Trans(S));
        tt -= n * ntn * skew;
        S = Trans(n) * tt;
        Matrix<> Sinv = 0.5 * (S + Trans(S));
        CalcInverse (Sinv);
        Matrix<> u(nc, m);                               // u = W0 t, block by block
        u = 0.0;
        for (int j : J)
          {
            int c = compof[j];
            if (comps[c][0] != j) continue;
            FlatArray<int> cd = comps[c];
            for (int a = 0; a < cd.Size(); a++)
              for (int b = 0; b < cd.Size(); b++)
                u.Row(loc[cd[a]]) += w0comp[c](a,b) * tt.Row(loc[cd[b]]);
          }
        Matrix<> ttu = Trans(tt) * u;
        CalcInverse (ttu);
        umat[v].SetSize (nc, 2*m); kmat[v].SetSize (2*m, 2*m);
        kmat[v] = 0.0;
        for (int i = 0; i < nc; i++)
          for (int k = 0; k < m; k++) { umat[v](i,k) = n(i,k); umat[v](i,m+k) = u(i,k); }
        for (int i = 0; i < m; i++)
          for (int k = 0; k < m; k++) { kmat[v](i,k) = Sinv(i,k); kmat[v](m+i,m+k) = -ttu(i,k); }
      });

    if (dense)
      {
        for (size_t v = 0; v < nv; v++)
          {
            FlatArray<int> J = cells[v];
            if (J.Size() == 0) continue;
            Matrix<> W = umat[v] * kmat[v] * Trans(umat[v]);
            matW->AddElementMatrix (J, J, W);
          }
        for (int c = 0; c < ncomp; c++) matW->AddElementMatrix (comps[c], comps[c], w0comp[c]);
        return { matW, matMinv, matM };
      }

    shared_ptr<BaseMatrix> wop = make_shared<LowRankCellInverse> (matW0, std::move(cells), std::move(umat), std::move(kmat));
    return { wop, matMinv, matM };
  }

}
