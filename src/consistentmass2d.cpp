#include <comp.hpp>
#include "intrules.hpp"
#include "hcurldualcells.hpp"
#include "h1primalcells.hpp"
#include "consistentmass.hpp"


namespace ngcomp
{

  static double IPow (double x, int n)
  {
    double r = 1;
    for (int i = 0; i < n; i++) r *= x;
    return r;
  }

  static double Binom (int n, int k)
  {
    double r = 1;
    for (int i = 1; i <= k; i++) r *= double(n-k+i)/i;
    return r;
  }

  // eigenvectors in the columns of v
  static void SymEigCols (const Matrix<> & a, Vector<> & lam, Matrix<> & v)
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

  static Matrix<> Rows (const Matrix<> & mat, FlatArray<int> ind)
  {
    Matrix<> res(ind.Size(), mat.Width());
    for (int i = 0; i < ind.Size(); i++) res.Row(i) = mat.Row(ind[i]);
    return res;
  }


  /*
    2D, e in HCurlDualCells, p in H1PrimalCells, same order:
    inverse mass of e (lumped blocks + low rank per dual cell), inverse mass and mass of p (block per element),
    consistent with the weak rot for divergence-free polynomial fields up to degree = order
  */
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMasses2D (shared_ptr<HCurlDualCells> fesE, shared_ptr<H1PrimalCells> fesH,
                      double rcond_curved, bool dense, LocalHeap & lh)
  {
    static Timer t("ConsistentMasses2D"); RegionTimer reg(t);
    auto ma = fesE->GetMeshAccess();
    if (ma->GetDimension() != 2) throw Exception("ConsistentMasses2D: 2D only");
    if (fesE->GetOrder() != fesH->GetOrder()) throw Exception("ConsistentMasses2D: equal orders expected");
    int deg = fesE->GetOrder();

    // potentials: monomials of degree 1..deg+1 (centred at the mesh), fields: their rotated gradients
    Array<IVec<2>> ms;
    for (int s = 1; s <= deg+1; s++)
      for (int a = s; a >= 0; a--)
        ms.Append (IVec<2>(a, s-a));
    int m = ms.Size();
    auto idx = [] (int i, int j) { int s = i+j; return (s-1)*(s+2)/2 + (s-i); };
    Array<int> top;
    for (int k = 0; k < m; k++)
      if (ms[k][0]+ms[k][1] == deg+1) top.Append(k);
    int nf = top.Size();

    size_t nE = fesE->GetNDof(), nH = fesH->GetNDof(), ne = ma->GetNE(VOL), nv = ma->GetNV();
    Vec<2> xm = 0.0;
    for (size_t v = 0; v < nv; v++) xm += ma->GetPoint<2>(v);
    xm *= 1.0/nv;

    auto qval = [&] (int k, Vec<2> x) { return IPow(x(0), ms[k][0]) * IPow(x(1), ms[k][1]); };
    auto pval = [&] (int k, Vec<2> x)
    {
      int a = ms[k][0], b = ms[k][1];
      return Vec<2> (b ? b*IPow(x(0),a)*IPow(x(1),b-1) : 0.0, a ? -a*IPow(x(0),a-1)*IPow(x(1),b) : 0.0);
    };
    auto center = [&] (Vec<2> x0)      // centred monomials in terms of the global ones (constants dropped)
    {
      Matrix<> A(m,m); A = 0.0;
      for (int k = 0; k < m; k++)
        {
          int a = ms[k][0], b = ms[k][1];
          for (int i = 0; i <= a; i++)
            for (int j = 0; j <= b; j++)
              if (i+j > 0)
                A(idx(i,j), k) += Binom(a,i)*IPow(-x0(0), a-i) * Binom(b,j)*IPow(-x0(1), b-j);
        }
      return A;
    };

    IntegrationRule irE = std::move(fesE->GetIntegrationRules()[ET_TRIG]);
    IntegrationRule irH = std::move(fesH->GetIntegrationRules()[ET_TRIG]);
    auto irs = ngcomp::GetIntegrationRules(2*deg+8);
    const IntegrationRule & irvol = irs[ET_TRIG];
    const IntegrationRule & irseg = irs[ET_SEGM];

    // nodal interpolants, node positions, dual cell of every dof, lumped masses
    Matrix<> N(nE, m), h0(nH, m), T(nE, m);
    Vector<> hone(nH), mh0(nH);
    Array<int> cell(nE);
    Array<Vec<2>> pos(nE);
    N = 0.0; h0 = 0.0; T = 0.0; hone = 0.0; mh0 = 0.0; cell = -1;
    struct NodeBlock { int d0, d1; Mat<2,2> mass; };
    Array<NodeBlock> nodeblocks;

    Array<DofId> dofsE, dofsH;
    for (size_t elnr = 0; elnr < ne; elnr++)
      {
        HeapReset hr(lh);
        ElementId ei(VOL, elnr);
        auto & felE = dynamic_cast<const HCurlFiniteElement<2>&> (fesE->GetFE(ei, lh));
        auto & felH = dynamic_cast<const ScalarFiniteElement<2>&> (fesH->GetFE(ei, lh));
        auto & trafo = ma->GetTrafo (ei, lh);
        fesE->GetDofNrs (ei, dofsE); fesH->GetDofNrs (ei, dofsH);
        auto vnums = ma->GetElement(ei).Vertices();
        int ndE = felE.GetNDof(), ndH = felH.GetNDof();
        Matrix<> shapeE(ndE, 2); Vector<> shapeH(ndH);

        for (auto & ip : irE)
          {
            MappedIntegrationPoint<2,2> mip(ip, trafo);
            Mat<2,2> jinv = mip.GetJacobianInverse();
            double w = ip.Weight() * fabs(mip.GetJacobiDet());
            Vec<2> x = mip.GetPoint() - xm;
            felE.CalcShape (ip, shapeE);
            int act[2], cnt = 0;
            for (int i = 0; i < ndE; i++)
              if (L2Norm(shapeE.Row(i)) > 1e-10)
                {
                  if (cnt == 2) throw Exception("ConsistentMasses2D: more than 2 dofs at a node");
                  act[cnt++] = i;
                }
            if (cnt != 2) throw Exception("ConsistentMasses2D: less than 2 dofs at a node");
            Mat<2,2> phi;      // rows: mapped shapes
            for (int j = 0; j < 2; j++) phi.Row(j) = Trans(jinv) * Vec<2>(shapeE.Row(act[j]));
            Mat<2,2> phitinv = Inv(Trans(phi));
            for (int k = 0; k < m; k++)
              {
                Vec<2> c = phitinv * pval(k, x);
                N(dofsE[act[0]], k) = c(0); N(dofsE[act[1]], k) = c(1);
              }
            double lam[3] = { ip(0), ip(1), 1-ip(0)-ip(1) };
            int own = 0;
            for (int j = 1; j < 3; j++) if (lam[j] > lam[own]) own = j;
            for (int j = 0; j < 2; j++)
              { pos[dofsE[act[j]]] = x; cell[dofsE[act[j]]] = vnums[own]; }
            nodeblocks.Append (NodeBlock { int(dofsE[act[0]]), int(dofsE[act[1]]), Mat<2,2>(w * phi * Trans(phi)) });
          }

        for (auto & ip : irH)
          {
            MappedIntegrationPoint<2,2> mip(ip, trafo);
            double w = ip.Weight() * fabs(mip.GetJacobiDet());
            Vec<2> x = mip.GetPoint() - xm;
            felH.CalcShape (ip, shapeH);
            for (int r = 0; r < ndH; r++)
              if (fabs(shapeH(r)) > 1e-10)
                {
                  for (int k = 0; k < m; k++) h0(dofsH[r], k) = qval(k, x) / shapeH(r);
                  hone(dofsH[r]) = 1.0/shapeH(r);
                  mh0(dofsH[r]) += w * sqr(shapeH(r));
                }
          }
      }

    // dual cells
    TableCreator<int> creator(nv);
    for ( ; !creator.Done(); creator++)
      for (size_t i = 0; i < nE; i++)
        if (cell[i] >= 0) creator.Add (cell[i], i);
    Table<int> cells = creator.MoveTable();
    Array<int> loc(nE); loc = -1;
    for (size_t v = 0; v < nv; v++)
      for (int j = 0; j < cells[v].Size(); j++) loc[cells[v][j]] = j;
    Array<Matrix<>> m0cell(nv);
    for (size_t v = 0; v < nv; v++) { m0cell[v].SetSize(cells[v].Size(), cells[v].Size()); m0cell[v] = 0.0; }
    for (auto & nb : nodeblocks)
      {
        auto & mc = m0cell[cell[nb.d0]];
        int d[2] = { loc[nb.d0], loc[nb.d1] };
        for (int i = 0; i < 2; i++)
          for (int j = 0; j < 2; j++) mc(d[i], d[j]) += nb.mass(i,j);
      }

    // element table of p for the block matrices
    TableCreator<int> creatorH(ne);
    for ( ; !creatorH.Done(); creatorH++)
      for (size_t elnr = 0; elnr < ne; elnr++)
        {
          fesH->GetDofNrs (ElementId(VOL,elnr), dofsH);
          for (auto d : dofsH) creatorH.Add (elnr, d);
        }
    Table<int> elsH = creatorH.MoveTable();
    auto matM = make_shared<SparseMatrix<double>> (nH, nH, elsH, elsH, false);
    auto matMinv = make_shared<ElementBlockMatrix> (nH, Table<int>(elsH));
    matM->AsVector() = 0.0;

    // per element: adjusted interpolants of the top-degree potentials, targets, mass of p
    Facet2ElementTrafo f2el(ET_TRIG);
    Array<IVec<2>> pairs;
    for (int a = 0; a < m; a++) for (int b = a+1; b < m; b++) pairs.Append (IVec<2>(a,b));

    for (size_t elnr = 0; elnr < ne; elnr++)
      {
        HeapReset hr(lh);
        ElementId ei(VOL, elnr);
        auto & felE = dynamic_cast<const HCurlFiniteElement<2>&> (fesE->GetFE(ei, lh));
        auto & felH = dynamic_cast<const ScalarFiniteElement<2>&> (fesH->GetFE(ei, lh));
        auto & trafo = ma->GetTrafo (ei, lh);
        fesE->GetDofNrs (ei, dofsE); fesH->GetDofNrs (ei, dofsH);
        auto vnums = ma->GetElement(ei).Vertices();
        int ndE = felE.GetNDof(), nh = felH.GetNDof();
        Matrix<> shapeE(ndE, 2), dshapeH(nh, 2); Vector<> shapeH(nh);
        Array<int> dE(ndE), dH(nh);
        for (int i = 0; i < ndE; i++) dE[i] = dofsE[i];
        for (int i = 0; i < nh; i++) dH[i] = dofsH[i];

        // sub-cell of every local dof
        Array<int> own(ndE); own = -1;
        for (auto & ip : irE)
          {
            felE.CalcShape (ip, shapeE);
            double lam[3] = { ip(0), ip(1), 1-ip(0)-ip(1) };
            int o = 0;
            for (int j = 1; j < 3; j++) if (lam[j] > lam[o]) o = j;
            for (int i = 0; i < ndE; i++)
              if (L2Norm(shapeE.Row(i)) > 1e-10) own[i] = o;
          }

        // weak rot (geometry-free up to the orientation), exact edge terms, exact Gram matrices
        Matrix<> CT(nh, ndE), face(ndE, m), GF(m, m), GP(m+1, m+1);
        CT = 0.0; face = 0.0; GF = 0.0; GP = 0.0;
        double vol = 0, sgn = 1;
        for (auto & ip : irvol)
          {
            MappedIntegrationPoint<2,2> mip(ip, trafo);
            sgn = mip.GetJacobiDet() > 0 ? 1 : -1;
            double w = ip.Weight() * fabs(mip.GetJacobiDet());
            Vec<2> x = mip.GetPoint() - xm;
            vol += w;
            felE.CalcShape (ip, shapeE);
            felH.CalcDShape (ip, dshapeH);
            for (int r = 0; r < nh; r++)
              {
                Vec<2> rot (dshapeH(r,1), -dshapeH(r,0));       // reference rot
                for (int i = 0; i < ndE; i++)
                  CT(r,i) += sgn * ip.Weight() * InnerProduct (Vec<2>(shapeE.Row(i)), rot);
              }
          }
        for (int f = 0; f < 3; f++)
          {
            IntegrationPoint ia = f2el(f, IntegrationPoint(0.0,0,0,0)), ib = f2el(f, IntegrationPoint(1.0,0,0,0));
            Vec<2> pa(ia(0), ia(1)), tau(ib(0)-ia(0), ib(1)-ia(1));
            Vec<2> rc = pa - Vec<2>(1.0/3, 1.0/3);
            if (rc(0)*tau(1) - rc(1)*tau(0) < 0) tau *= -1;     // counterclockwise
            for (auto & ips : irseg)
              {
                IntegrationPoint ip = f2el(f, ips);
                MappedIntegrationPoint<2,2> mip(ip, trafo);
                Vec<2> x = mip.GetPoint() - xm;
                felE.CalcShape (ip, shapeE);
                felH.CalcShape (ip, shapeH);
                for (int i = 0; i < ndE; i++)
                  {
                    double et = sgn * ips.Weight() * InnerProduct (Vec<2>(shapeE.Row(i)), tau);
                    for (int r = 0; r < nh; r++) CT(r,i) += et * shapeH(r);
                    for (int k = 0; k < m; k++) face(i,k) += et * qval(k, x);
                  }
              }
          }

        Vec<2> vp[3];
        for (int j = 0; j < 3; j++) vp[j] = ma->GetPoint<2>(vnums[j]) - xm;
        Vec<2> x0 = 1.0/3 * (vp[0]+vp[1]+vp[2]);
        Vec<2> e1 = vp[1]-vp[0], e2 = vp[2]-vp[0];
        bool iscurved = fabs(0.5*fabs(e1(0)*e2(1)-e1(1)*e2(0)) - vol) > 1e-10*vol;
        double hT = sqrt(2*vol);

        Matrix<> A = center(x0);
        for (int k = 0; k < m; k++) A.Col(k) *= IPow(1/hT, ms[k][0]+ms[k][1]-1);
        Matrix<> NT = Rows(N, dE) * A, hc = Rows(h0, dH) * A, faceA = face * A;
        // Gram matrices directly in scaled element coordinates (transforming global ones loses (diam/hT)^(2deg))
        for (auto & ip : irvol)
          {
            MappedIntegrationPoint<2,2> mip(ip, trafo);
            double w = ip.Weight() * fabs(mip.GetJacobiDet());
            Vec<2> y = (1/hT) * (mip.GetPoint() - xm - x0);
            Vector<> q1(m+1); Matrix<> pv(m, 2);
            q1(0) = 1;
            for (int k = 0; k < m; k++) { q1(k+1) = qval(k, y); pv.Row(k) = pval(k, y); }
            GF += w * pv * Trans(pv);
            GP += w * q1 * Trans(q1);
          }
        Matrix<> G = GF;

        Array<Matrix<>> P(3), S0(3);
        for (int v = 0; v < 3; v++)
          {
            Array<int> qd;
            for (int i = 0; i < ndE; i++) if (own[i] == v) qd.Append(i);
            Matrix<> CTq(nh, qd.Size());
            for (int j = 0; j < qd.Size(); j++) CTq.Col(j) = CT.Col(qd[j]);
            Matrix<> NTq = Rows(NT, qd), faceq = Rows(faceA, qd);
            P[v] = CTq * NTq;
            S0[v] = Trans(NTq) * (Trans(CTq) * hc - faceq);
          }

        int nrows = 3*pairs.Size() + m*(m+1)/2, nu = nh*nf;
        Matrix<> Am(nrows, nu); Vector<> bb(nrows);
        Am = 0.0; bb = 0.0;
        Array<int> fpos(m); fpos = -1;
        for (int j = 0; j < nf; j++) fpos[top[j]] = j;
        int row = 0;
        for (int v = 0; v < 3; v++)          // symmetry on every sub-cell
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
              for (int v = 0; v < 3; v++)
                {
                  if (fpos[b] >= 0) for (int r = 0; r < nh; r++) Am(row, r*nf+fpos[b]) += 0.5*P[v](r,a);
                  if (fpos[a] >= 0) for (int r = 0; r < nh; r++) Am(row, r*nf+fpos[a]) += 0.5*P[v](r,b);
                  tot += 0.5*(S0[v](a,b) + S0[v](b,a));
                }
              bb(row) = G(a,b) - tot;
              row++;
            }
        Am *= hT/vol; bb *= 1/vol;

        // least-norm least-squares solution; curved: drop the directions that are singular on straight elements
        Matrix<> ata = Trans(Am) * Am, evec;
        Vector<> g = Trans(Am) * bb, lam, z(nu);
        SymEigCols (ata, lam, evec);
        double lmax = 0;
        for (int i = 0; i < nu; i++) lmax = max(lmax, lam(i));
        double thr = (iscurved ? sqr(rcond_curved) : 1e-12) * lmax;
        z = 0.0;
        for (int i = 0; i < nu; i++)
          if (lam(i) > thr)
            z += (InnerProduct(evec.Col(i), g) / lam(i)) * evec.Col(i);

        Matrix<> delta(nh, m); delta = 0.0;
        for (int r = 0; r < nh; r++)
          for (int j = 0; j < nf; j++) delta(r, top[j]) = hT * z(r*nf+j);

        Matrix<> Ai = A; CalcInverse (Ai);
        Matrix<> hadj = hc + delta;
        Matrix<> Tel = (Trans(CT) * hadj - faceA) * Ai;
        for (int i = 0; i < ndE; i++) T.Row(dE[i]) += Tel.Row(i);

        // mass of p: exact on the (adjusted) interpolants of the polynomials, lumped on the rest
        // interpolants of ((x-x0)/hT)^ms: hadj holds them without their constant and scaled by hT^(1-|ms|)
        Matrix<> nmat(nh, m+1);
        for (int r = 0; r < nh; r++)
          {
            nmat(r,0) = hone(dH[r]);
            for (int k = 0; k < m; k++)
              {
                int s = ms[k][0]+ms[k][1];
                double c = IPow(-x0(0), ms[k][0]) * IPow(-x0(1), ms[k][1]);
                nmat(r,k+1) = hadj(r,k)/hT + c * hone(dH[r]) / IPow(hT, s);
              }
          }
        Matrix<> gr = GP, Q;
        Vector<> glam;
        SymEigCols (gr, glam, Q);
        for (int k = 0; k <= m; k++) Q.Col(k) *= 1/sqrt(glam(k));
        nmat = Matrix<>(nmat * Q);
        Matrix<> M0(nh, nh); M0 = 0.0;
        for (int r = 0; r < nh; r++) M0(r,r) = mh0(dH[r]);
        Matrix<> ntm = Trans(nmat) * M0, nmn = ntm * nmat;
        CalcInverse (nmn);
        Matrix<> Amass = nmn * ntm;                      // (m+1) x nh
        Matrix<> Pc = Identity(nh) - nmat * Amass;
        Matrix<> MT = Trans(Amass) * Amass + Trans(Pc) * M0 * Pc;
        Matrix<> MTinv = MT; CalcInverse (MTinv);
        matM->AddElementMatrix (dH, dH, MT);
        matMinv->Block(elnr) = MTinv;
      }

    // inverse mass of e: secant update of the lumped inverse on every dual cell, W t = n,
    // stored as lumped node-block inverse + U K U^T per dual cell (K of minimal rank)
    // lumped blocks = connected components of the node pairs
    Array<int> parent(nE);
    for (size_t i = 0; i < nE; i++) parent[i] = i;
    auto find = [&] (int i) { while (parent[i] != i) i = parent[i] = parent[parent[i]]; return i; };
    for (auto & nb : nodeblocks)
      {
        int a = find(nb.d0), b = find(nb.d1);
        if (a != b) parent[a] = b;
      }
    Array<int> compnr(nE); compnr = -1;
    int ncomp = 0;
    for (size_t i = 0; i < nE; i++)
      if (cell[i] >= 0 && compnr[find(i)] < 0) compnr[find(i)] = ncomp++;
    TableCreator<int> creatorN(ncomp);
    for ( ; !creatorN.Done(); creatorN++)
      for (size_t i = 0; i < nE; i++)
        if (cell[i] >= 0) creatorN.Add (compnr[find(i)], i);
    Table<int> comps = creatorN.MoveTable();
    auto matW0 = make_shared<SparseMatrix<double>> (nE, nE, comps, comps, false);
    auto matM0 = make_shared<SparseMatrix<double>> (nE, nE, comps, comps, false);
    matM0->AsVector() = 0.0;
    matW0->AsVector() = 0.0;
    for (int c = 0; c < ncomp; c++)
      {
        FlatArray<int> cd = comps[c];
        auto & mc = m0cell[cell[cd[0]]];
        Matrix<> b(cd.Size(), cd.Size());
        for (int i = 0; i < cd.Size(); i++)
          for (int j = 0; j < cd.Size(); j++) b(i,j) = mc(loc[cd[i]], loc[cd[j]]);
        matM0->AddElementMatrix (cd, cd, b);
        CalcInverse (b);
        matW0->AddElementMatrix (cd, cd, b);
      }

    Array<Matrix<>> umat(nv), kmat(nv), umatM(nv), kmatM(nv), wfull(dense ? nv : 0);
    ParallelFor (nv, [&] (size_t v)
      {
        FlatArray<int> J = cells[v];
        int nc = J.Size();
        if (nc == 0) return;
        Vec<2> xc = 0.0, pmin = pos[J[0]], pmax = pos[J[0]];
        for (int j : J)
          {
            xc += pos[j];
            for (int i = 0; i < 2; i++) { pmin(i) = min(pmin(i), pos[j](i)); pmax(i) = max(pmax(i), pos[j](i)); }
          }
        xc *= 1.0/nc;
        double hD = sqrt((pmax(0)-pmin(0))*(pmax(1)-pmin(1)) + 1e-300);
        Matrix<> A = center(xc);
        for (int k = 0; k < m; k++) A.Col(k) *= IPow(1/hD, ms[k][0]+ms[k][1]-1);
        Matrix<> n = Rows(N, J) * A, tt = Rows(T, J) * A;
        Matrix<> w0 = m0cell[v]; CalcInverse (w0);
        Matrix<> S = Trans(n) * tt, ntn = Trans(n) * n;
        CalcInverse (ntn);
        Matrix<> skew = 0.5 * (S - Trans(S));
        tt -= n * ntn * skew;
        S = Trans(n) * tt;
        Matrix<> Ssym = 0.5 * (S + Trans(S));
        CalcInverse (Ssym);
        Matrix<> u = w0 * tt, ttu = Trans(tt) * u;
        CalcInverse (ttu);
        // W - w0 = n S^-1 n^T - u (t^T u)^-1 u^T. The lumped inverse is consistent for the fields below
        // the top degree (w0 t_c = n_c), so their parts cancel; the rest are Schur complements on the top fields
        int nr = nf, ncs = m - nf;
        Array<int> ic, ir;
        for (int k = 0; k < m; k++)
          (ms[k][0]+ms[k][1] == deg+1 ? ir : ic).Append(k);
        Matrix<> Sfull = Ssym; CalcInverse (Sfull);         // Ssym holds S^-1
        Matrix<> Tfull = ttu; CalcInverse (Tfull);          // ttu holds (t^T u)^-1
        auto reduce = [&] (const Matrix<> & X, const Matrix<> & M, Matrix<> & Xr, Matrix<> & Sr)
        {
          Matrix<> Mcc(ncs, ncs), Mcr(ncs, nr), Mrr(nr, nr), Xc(nc, ncs);
          Xr.SetSize(nc, nr);
          for (int a = 0; a < ncs; a++)
            {
              Xc.Col(a) = X.Col(ic[a]);
              for (int b = 0; b < ncs; b++) Mcc(a,b) = M(ic[a], ic[b]);
              for (int b = 0; b < nr; b++) Mcr(a,b) = M(ic[a], ir[b]);
            }
          for (int a = 0; a < nr; a++)
            {
              Xr.Col(a) = X.Col(ir[a]);
              for (int b = 0; b < nr; b++) Mrr(a,b) = M(ir[a], ir[b]);
            }
          if (ncs) CalcInverse (Mcc);
          Matrix<> P = Mcc * Mcr;
          Xr -= Xc * P;
          Sr = Mrr - Trans(Mcr) * P;
          CalcInverse (Sr);
        };
        Matrix<> nt, Si, ut, Ti;
        reduce (n, Sfull, nt, Si);
        reduce (u, Tfull, ut, Ti);
        umat[v].SetSize (nc, 2*nr); kmat[v].SetSize (2*nr, 2*nr);
        kmat[v] = 0.0;
        for (int i = 0; i < nc; i++)
          for (int k = 0; k < nr; k++) { umat[v](i,k) = nt(i,k); umat[v](i,nr+k) = ut(i,k); }
        for (int i = 0; i < nr; i++)
          for (int k = 0; k < nr; k++) { kmat[v](i,k) = Si(i,k); kmat[v](nr+i,nr+k) = -Ti(i,k); }
        // mass by Woodbury: (W0 + U K U^T)^-1 = M0 - M0 U (K^-1 + U^T M0 U)^-1 U^T M0
        Matrix<> m0u = m0cell[v] * umat[v], core = kmat[v];
        CalcInverse (core);
        core += Trans(umat[v]) * m0u;
        CalcInverse (core);
        umatM[v] = std::move(m0u);
        kmatM[v] = -core;
        if (dense)
          wfull[v] = w0 + n * Ssym * Trans(n) - u * ttu * Trans(u);
      });

    if (dense)
      {
        auto matW = make_shared<SparseMatrix<double>> (nE, nE, cells, cells, false);
        auto matME = make_shared<SparseMatrix<double>> (nE, nE, cells, cells, false);
        matW->AsVector() = 0.0; matME->AsVector() = 0.0;
        for (size_t v = 0; v < nv; v++)
          {
            FlatArray<int> J = cells[v];
            if (J.Size() == 0) continue;
            matW->AddElementMatrix (J, J, wfull[v]);
            Matrix<> me = wfull[v];
            CalcInverse (me);
            matME->AddElementMatrix (J, J, me);
          }
        return { matW, matMinv, matM, matME };
      }

    Table<int> cells2(cells);
    shared_ptr<BaseMatrix> mop = make_shared<LowRankCellMatrix> (matM0, std::move(cells2), std::move(umatM), std::move(kmatM));
    shared_ptr<BaseMatrix> wop = make_shared<LowRankCellMatrix> (matW0, std::move(cells), std::move(umat), std::move(kmat));
    return { wop, matMinv, matM, mop };
  }

}
