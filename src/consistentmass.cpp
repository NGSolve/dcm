#include <comp.hpp>
#include "intrules.hpp"
#include "supersparse.hpp"
#include "hcurldualcells.hpp"
#include "hcurlprimalcells.hpp"
#include "consistentmass.hpp"


namespace ngcomp
{

  inline Mat<3,3> CrossMat (Vec<3> v)
  {
    Mat<3,3> m = 0.0;
    m(0,1) = -v(2); m(0,2) = v(1);
    m(1,0) = v(2);  m(1,2) = -v(0);
    m(2,0) = -v(1); m(2,1) = v(0);
    return m;
  }

  inline double MinEigSym (Mat<3,3> a)
  {
    double p1 = sqr(a(0,1)) + sqr(a(0,2)) + sqr(a(1,2));
    double q = (a(0,0)+a(1,1)+a(2,2))/3;
    double p2 = sqr(a(0,0)-q) + sqr(a(1,1)-q) + sqr(a(2,2)-q) + 2*p1;
    double p = sqrt(p2/6);
    if (p < 1e-14*fabs(q)) return q;
    Mat<3,3> b = 1/p * (a - q*Id<3>());
    double r = max(-1.0, min(1.0, 0.5*Det(b)));
    return q + 2*p*cos(acos(r)/3 + 2*M_PI/3);
  }

  // reference data of one element class
  struct ConsistentRefData
  {
    int ndE, ndH, nq;
    Array<array<int,3>> loc;      // local dofs of E node
    Array<Mat<3,3>> vhat;         // shapes at node
    Array<Mat<3,3>> q0;
    Matrix<> mall;                // ndH x 3 nq
    Matrix<> shapesH;             // ndH x 3 nqH
    Array<double> wH, wE;
    Matrix<> nhat, rtilde;        // ndH x 3
  };


  static void CalcRefData (const HCurlDualCells & fesE, const HCurlPrimalCells & fesH,
                           ElementId ei, ConsistentRefData & rd, LocalHeap & lh)
  {
    HeapReset hr(lh);
    auto & felE = dynamic_cast<const HCurlFiniteElement<3>&> (fesE.GetFE(ei, lh));
    auto & felH = dynamic_cast<const HCurlFiniteElement<3>&> (fesH.GetFE(ei, lh));
    int ndE = felE.GetNDof(), ndH = felH.GetNDof();
    rd.ndE = ndE; rd.ndH = ndH;

    IntegrationRule irE = std::move(fesE.GetIntegrationRules()[ET_TET]);
    IntegrationRule irH = std::move(fesH.GetIntegrationRules()[ET_TET]);
    int nq = irE.Size();
    rd.nq = nq;
    if (3*nq != ndE) throw Exception("ConsistentMasses: 3 dofs per node expected");

    Matrix<> shapeE(ndE, 3), shapeH(ndH, 3), curlH(ndH, 3);

    // nodes of E
    rd.loc.SetSize(nq); rd.vhat.SetSize(nq); rd.q0.SetSize(nq); rd.wE.SetSize(nq);
    Array<Vec<3>> xn(nq);
    Array<Mat<3,3>> nh(nq);
    Array<int> used(ndE); used = 0;
    for (int q = 0; q < nq; q++)
      {
        felE.CalcShape (irE[q], shapeE);
        int cnt = 0;
        for (int i = 0; i < ndE; i++)
          if (L2Norm(shapeE.Row(i)) > 1e-10)
            {
              if (cnt == 3) throw Exception("ConsistentMasses: more than 3 dofs at node");
              rd.loc[q][cnt] = i;
              rd.vhat[q].Row(cnt) = shapeE.Row(i);
              used[i]++;
              cnt++;
            }
        if (cnt != 3) throw Exception("ConsistentMasses: less than 3 dofs at node");
        xn[q] = Vec<3> (irE[q](0), irE[q](1), irE[q](2));
        rd.wE[q] = irE[q].Weight();
        nh[q] = Trans(Inv(rd.vhat[q]));
      }
    for (int i = 0; i < ndE; i++)
      if (used[i] != 1) throw Exception("ConsistentMasses: E basis not nodal");

    // curl matrix, boundary moments of E
    Matrix<> cref(ndH, ndE), b0(ndE, 3), m0(ndE, 3);
    cref = 0.0; b0 = 0.0; m0 = 0.0;

    auto irs = ngcomp::GetIntegrationRules(2*fesE.GetOrder()+4);
    const IntegrationRule & irvol = irs[ET_TET];
    const IntegrationRule & irtrig = irs[ET_TRIG];

    for (auto & ip : irvol)
      {
        felE.CalcShape (ip, shapeE);
        felH.CalcCurlShape (ip, curlH);
        cref += ip.Weight() * curlH * Trans(shapeE);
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

        for (auto & ipf : irtrig)
          {
            IntegrationPoint ip = f2el(f, ipf);
            Vec<3> x(ip(0), ip(1), ip(2));
            felE.CalcShape (ip, shapeE);
            felH.CalcShape (ip, shapeH);
            for (int i = 0; i < ndE; i++)
              {
                Vec<3> nxphi = ipf.Weight() * Cross (nu, Vec<3>(shapeE.Row(i)));
                b0.Row(i) += nxphi;
                m0.Row(i) += Cross (x, nxphi);
                for (int r = 0; r < ndH; r++)
                  cref(r,i) += InnerProduct (shapeH.Row(r), nxphi);
              }
          }
      }

    // H: lumped data, interpolation of constants and of c x X / 2
    int nqH = irH.Size();
    rd.shapesH.SetSize (ndH, 3*nqH);
    rd.wH.SetSize (nqH);
    Matrix<> mh(ndH, ndH), rhsn(ndH, 3), rhsh(ndH, 3);
    mh = 0.0; rhsn = 0.0; rhsh = 0.0;
    for (int q = 0; q < nqH; q++)
      {
        felH.CalcShape (irH[q], shapeH);
        for (int i = 0; i < ndH; i++)
          for (int j = 0; j < 3; j++)
            if (fabs(shapeH(i,j)) < 1e-10) shapeH(i,j) = 0;
        rd.shapesH.Cols(3*q, 3*q+3) = shapeH;
        double w = irH[q].Weight();
        rd.wH[q] = w;
        Mat<3,3> fq = -0.5 * CrossMat (Vec<3>(irH[q](0), irH[q](1), irH[q](2)));
        mh += w * shapeH * Trans(shapeH);
        rhsn += w * shapeH;
        rhsh += w * shapeH * fq;
      }
    CalcInverse (mh);
    rd.nhat.SetSize (ndH, 3);
    rd.nhat = mh * rhsn;
    Matrix<> hhat(ndH, 3);
    hhat = mh * rhsh;

    // weak curl of the interpolated linear field
    Matrix<> ehat(ndE, 3);
    for (int q = 0; q < nq; q++)
      {
        Mat<3,3> ef = nh[q] * (-0.5 * CrossMat(xn[q]));
        for (int k = 0; k < 3; k++)
          ehat.Row(rd.loc[q][k]) = ef.Row(k);
      }
    rd.rtilde.SetSize (ndH, 3);
    rd.rtilde = 6.0 * cref * ehat;

    Matrix<> check(3,3);
    check = Trans(rd.rtilde) * rd.nhat;
    for (int i = 0; i < 3; i++) check(i,i) -= 1;
    if (L2Norm(check) > 1e-8)
      throw Exception("ConsistentMasses: reference curl test failed, err = "+ToString(L2Norm(check)));

    // node data for the E mass
    rd.mall.SetSize (ndH, 3*nq);
    for (int q = 0; q < nq; q++)
      {
        Matrix<> cq(ndH, 3), mm(3,3), hq(ndH,3);
        for (int k = 0; k < 3; k++)
          {
            cq.Col(k) = cref.Col(rd.loc[q][k]);
            mm.Row(k) = Vec<3>(m0.Row(rd.loc[q][k])) - Cross (xn[q], Vec<3>(b0.Row(rd.loc[q][k])));
          }
        Matrix<> mq(ndH, 3);
        mq = cq * nh[q];
        rd.mall.Cols(3*q, 3*q+3) = mq;
        hq = hhat + 0.5 * rd.nhat * CrossMat(xn[q]);
        Matrix<> q0(3,3);
        q0 = Trans(mq) * hq - 0.5 * Trans(nh[q]) * mm;
        rd.q0[q] = q0;
      }
  }



  // (I-P) W0 (I-P)^T + N K N^T, P = N R^T per element class
  class ConsistentHodgeInverse : public BaseMatrix
  {
    shared_ptr<BaseMatrix> w0;
    Array<Matrix<>> nhat, rtilde;
    Array<short> classnr;
    Array<size_t> first;
    Array<Mat<3,3>> kmat;
    mutable Array<Vec<3>> avals;
    shared_ptr<BaseVector> tmp, wtmp;
  public:
    ConsistentHodgeInverse (shared_ptr<BaseMatrix> aw0, Array<Matrix<>> && anhat, Array<Matrix<>> && artilde,
                            Array<short> && aclassnr, Array<size_t> && afirst, Array<Mat<3,3>> && akmat)
      : w0(aw0), nhat(std::move(anhat)), rtilde(std::move(artilde)),
        classnr(std::move(aclassnr)), first(std::move(afirst)), kmat(std::move(akmat))
    {
      avals.SetSize (classnr.Size());
      tmp = w0->CreateRowVector();
      wtmp = w0->CreateColVector();
    }

    bool IsComplex() const override { return false; }
    int VHeight() const override { return w0->VHeight(); }
    int VWidth() const override { return w0->VWidth(); }
    AutoVector CreateRowVector () const override { return w0->CreateRowVector(); }
    AutoVector CreateColVector () const override { return w0->CreateColVector(); }
    VecFormat RowFormat () const override { return w0->RowFormat(); }
    VecFormat ColFormat () const override { return w0->ColFormat(); }

    void MultAdd (double s, const BaseVector & x, BaseVector & y) const override
    {
      static Timer t("ConsistentHodgeInverse::MultAdd"); RegionTimer reg(t);
      auto fx = x.FV<double>();
      auto fy = y.FV<double>();
      auto ft = tmp->FV<double>();
      auto fw = wtmp->FV<double>();

      ParallelFor (classnr.Size(), [&] (size_t el)
                   {
                     IntRange r(first[el], first[el+1]);
                     auto & n = nhat[classnr[el]];
                     auto & rt = rtilde[classnr[el]];
                     Vec<3> a = Trans(n) * fx.Range(r);
                     avals[el] = a;
                     ft.Range(r) = fx.Range(r) - rt * a;
                   }, TasksPerThread(4));

      w0->Mult (*tmp, *wtmp);

      ParallelFor (classnr.Size(), [&] (size_t el)
                   {
                     IntRange r(first[el], first[el+1]);
                     auto & n = nhat[classnr[el]];
                     auto & rt = rtilde[classnr[el]];
                     Vec<3> b = Trans(rt) * fw.Range(r);
                     Vec<3> c = kmat[el] * avals[el] - b;
                     fy.Range(r) += s * (fw.Range(r) + n * c);
                   }, TasksPerThread(4));
    }
  };



  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMasses (shared_ptr<HCurlDualCells> fesE, shared_ptr<HCurlPrimalCells> fesH,
                    bool fixE, bool fixH, double minratio, LocalHeap & lh)
  {
    static Timer t("ConsistentMasses"); RegionTimer reg(t);
    static Timer tref("ConsistentMasses - reference");
    static Timer tel("ConsistentMasses - elements");
    static Timer tsp("ConsistentMasses - sparse");

    auto ma = fesE->GetMeshAccess();
    if (ma->GetDimension() != 3) throw Exception("ConsistentMasses: only 3D");
    size_t ne = ma->GetNE(VOL);

    shared_ptr<BaseMatrix> massE = fesE->GetMassOperator (nullptr, nullptr, lh);
    shared_ptr<BaseMatrix> invH = fesH->GetMassOperator (nullptr, nullptr, lh)->InverseMatrix();
    shared_ptr<BaseMatrix> invE;
    if (!fixE && !fixH) return { massE, invH, massE->InverseMatrix() };

    Array<short> classnr(ne);
    ma->IterateElements
      (VOL, lh, [&] (auto el, LocalHeap & llh)
       {
         classnr[el.Nr()] = ET_trait<ET_TET>::GetClassNr(el.Vertices());
       });

    int maxclass = 0;
    for (auto c : classnr) maxclass = max(maxclass, int(c));
    Array<ConsistentRefData> refdata(maxclass+1);
    Array<bool> have(maxclass+1); have = false;
    tref.Start();
    for (size_t i = 0; i < ne; i++)
      if (!have[classnr[i]])
        {
          CalcRefData (*fesE, *fesH, ElementId(VOL,i), refdata[classnr[i]], lh);
          have[classnr[i]] = true;
        }
    tref.Stop();

    if (fixH)
      {
        Array<Matrix<>> nhat(maxclass+1), rtilde(maxclass+1);
        for (int c = 0; c <= maxclass; c++)
          if (have[c])
            {
              nhat[c] = refdata[c].nhat;
              rtilde[c] = refdata[c].rtilde;
            }
        Array<size_t> first(ne+1);
        Array<Mat<3,3>> kmat(ne);
        ParallelForRange (ne, [&] (IntRange myrange)
                          {
                            auto mylh = lh.Split();
                            Array<DofId> dofs;
                            for (auto i : myrange)
                              {
                                HeapReset hr(mylh);
                                fesH->GetDofNrs (ElementId(VOL,i), dofs);
                                first[i] = dofs[0];
                                auto & trafo = ma->GetTrafo (ElementId(VOL,i), mylh);
                                MappedIntegrationPoint<3,3> mip(IntegrationPoint(0.25,0.25,0.25), trafo);
                                Mat<3,3> a = mip.GetJacobian();
                                kmat[i] = 6.0/fabs(mip.GetJacobiDet()) * Trans(a) * a;
                              }
                          });
        first[ne] = fesH->GetNDof();
        Array<short> cls(classnr);
        invH = make_shared<ConsistentHodgeInverse> (invH, std::move(nhat), std::move(rtilde),
                                                    std::move(cls), std::move(first), std::move(kmat));
      }

    if (fixE)
      {
        Array<int> rowind, colind;
        Array<double> values;
        MyMutex COOmutex;
        size_t nlimited = 0;
        double worst = 1;

        tel.Start();
        ParallelForRange (ne, [&] (IntRange myrange)
          {
            auto mylh = lh.Split();
            Array<int> myrowind, mycolind;
            Array<double> myvalues;
            Array<DofId> dofs;
            size_t mylimited = 0;
            double myworst = 1;

            for (auto elnr : myrange)
              {
                HeapReset hr(mylh);
                auto & rd = refdata[classnr[elnr]];
                int nq = rd.nq, ndH = rd.ndH;
                int nsys = 3*(nq-1);

                auto & trafo = ma->GetTrafo (ElementId(VOL,elnr), mylh);
                MappedIntegrationPoint<3,3> mip(IntegrationPoint(0.25,0.25,0.25), trafo);
                Mat<3,3> a = mip.GetJacobian();
                Mat<3,3> ainv = mip.GetJacobianInverse();
                Mat<3,3> ginv = ainv * Trans(ainv);
                double det = fabs(mip.GetJacobiDet());
                fesE->GetDofNrs (ElementId(VOL,elnr), dofs);

                // lumped H mass in reference dofs
                FlatMatrix<> mh(ndH, ndH, mylh);
                mh = 0.0;
                for (int q = 0; q < rd.wH.Size(); q++)
                  {
                    auto sq = rd.shapesH.Cols(3*q, 3*q+3);
                    FlatMatrix<> sg(ndH, 3, mylh);
                    sg = rd.wH[q] * sq * ginv;
                    mh += sg * Trans(sq);
                  }
                CalcInverse (mh);

                FlatMatrix<> xm(ndH, 3*nq, mylh), gam(3*nq, 3*nq, mylh);
                xm = mh * rd.mall;
                gam = Trans(rd.mall) * xm;

                // gam_jk <- A gam_jk A^T
                for (int j = 0; j < nq; j++)
                  for (int k = 0; k < nq; k++)
                    {
                      Mat<3,3> g = gam.Rows(3*j,3*j+3).Cols(3*k,3*k+3);
                      Mat<3,3> ag = a * g * Trans(a);
                      gam.Rows(3*j,3*j+3).Cols(3*k,3*k+3) = ag;
                    }

                FlatArray<Mat<3,3>> s0(nq, mylh);
                for (int j = 0; j < nq; j++)
                  s0[j] = a * rd.q0[j] * ainv;

                // symmetry of all node matrices
                static const int pa[] = { 0, 0, 1 }, pc[] = { 1, 2, 2 };
                FlatMatrix<> kmat(nsys, nsys, mylh);
                FlatVector<> rhs(nsys, mylh), lam(nsys, mylh);
                for (int j = 0; j < nq-1; j++)
                  for (int p = 0; p < 3; p++)
                    {
                      int aa = pa[p], cc = pc[p];
                      rhs(3*j+p) = -(s0[j](aa,cc) - s0[j](cc,aa));
                      for (int k = 0; k < nq-1; k++)
                        for (int p2 = 0; p2 < 3; p2++)
                          {
                            int a2 = pa[p2], c2 = pc[p2];
                            auto g = [&] (int r, int c) { return gam(3*j+r, 3*k+c); };
                            double val = 0;
                            if (cc == c2) val += g(aa,a2);
                            if (cc == a2) val -= g(aa,c2);
                            if (aa == c2) val -= g(cc,a2);
                            if (aa == a2) val += g(cc,c2);
                            kmat(3*j+p, 3*k+p2) = val;
                          }
                    }
                CalcInverse (kmat);
                lam = kmat * rhs;

                for (int j = 0; j < nq; j++)
                  {
                    Mat<3,3> sig = s0[j];
                    for (int k = 0; k < nq-1; k++)
                      {
                        Mat<3,3> lk = 0.0;
                        for (int p = 0; p < 3; p++)
                          {
                            lk(pa[p], pc[p]) = lam(3*k+p);
                            lk(pc[p], pa[p]) = -lam(3*k+p);
                          }
                        Mat<3,3> g = gam.Rows(3*j,3*j+3).Cols(3*k,3*k+3);
                        sig += g * lk;
                      }
                    Mat<3,3> sym = 0.5 * (sig + Trans(sig));
                    // keep the block above minratio * lumped
                    double wl = rd.wE[j];
                    double mine = MinEigSym (sym);
                    myworst = min(myworst, mine/wl);
                    if (mine < minratio*wl)
                      {
                        double theta = (minratio*wl - mine) / (wl - mine);
                        sym = (1-theta) * sym + theta*wl * Id<3>();
                        mylimited++;
                      }
                    sym *= det;
                    Mat<3,3> v = rd.vhat[j] * ainv;
                    Mat<3,3> b = v * sym * Trans(v);
                    for (int r = 0; r < 3; r++)
                      for (int c = 0; c < 3; c++)
                        {
                          myrowind.Append (dofs[rd.loc[j][r]]);
                          mycolind.Append (dofs[rd.loc[j][c]]);
                          myvalues.Append (b(r,c));
                        }
                  }
              }

            COOmutex.lock();
            rowind += myrowind;
            colind += mycolind;
            values += myvalues;
            nlimited += mylimited;
            worst = min(worst, myworst);
            COOmutex.unlock();
          });
        tel.Stop();
        cout << IM(3) << "ConsistentMasses: smallest node block / lumped = " << worst
             << ", limited " << nlimited << " of " << ne*refdata[classnr[0]].nq << endl;

        tsp.Start();
        auto spmat = SparseMatrix<double>::CreateFromCOO (rowind, colind, values, fesE->GetNDof(), fesE->GetNDof());
        invE = BlockDiagonalInverse (*spmat);
        massE = make_shared<MySuperSparseMatrix> (std::move(*spmat));
        tsp.Stop();
      }

    if (!invE) invE = massE->InverseMatrix();
    return { massE, invH, invE };
  }

}
