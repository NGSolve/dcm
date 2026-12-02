#ifndef FILE_CONSISTENTMASS
#define FILE_CONSISTENTMASS

namespace ngcomp
{
  class HCurlDualCells;
  class HCurlPrimalCells;
  class H1PrimalCells;
  class HDivDualCells;

  // block-diagonal matrix with dense blocks on disjoint dof sets (one per element)
  class ElementBlockMatrix : public BaseMatrix
  {
    size_t n;
    Table<int> dofs;
    Array<size_t> first;
    Array<double> data;
  public:
    ElementBlockMatrix (size_t an, Table<int> && adofs)
      : n(an), dofs(std::move(adofs)), first(dofs.Size()+1)
    {
      Array<int> cnt(n); cnt = 0;
      first[0] = 0;
      for (size_t i = 0; i < dofs.Size(); i++)
        {
          first[i+1] = first[i] + sqr(dofs[i].Size());
          for (int d : dofs[i])
            if (cnt[d]++) throw Exception ("ElementBlockMatrix: blocks are not disjoint");
        }
      data.SetSize (first.Last());
      data = 0.0;
    }
    FlatMatrix<> Block (size_t i) { return FlatMatrix<> (dofs[i].Size(), dofs[i].Size(), &data[first[i]]); }

    bool IsComplex() const override { return false; }
    int VHeight() const override { return n; }
    int VWidth() const override { return n; }
    AutoVector CreateRowVector () const override { return make_unique<VVector<double>> (n); }
    AutoVector CreateColVector () const override { return make_unique<VVector<double>> (n); }
    VecFormat RowFormat () const override { return VecFormat (n); }
    VecFormat ColFormat () const override { return VecFormat (n); }

    void MultAdd (double s, const BaseVector & x, BaseVector & y) const override
    {
      static Timer t("ElementBlockMatrix::MultAdd"); RegionTimer reg(t);
      auto fx = x.FV<double>();
      auto fy = y.FV<double>();
      ParallelForRange (dofs.Size(), [&] (IntRange r)
        {
          LocalHeap & lh = TLHeap();
          for (size_t i : r)
            {
              HeapReset hr(lh);
              FlatArray<int> d = dofs[i];
              int nd = d.Size();
              FlatMatrix<> b(nd, nd, const_cast<double*>(&data[first[i]]));
              FlatVector<> xl(nd, lh), yl(nd, lh);
              for (int j = 0; j < nd; j++) xl(j) = fx(d[j]);
              yl = b * xl;
              for (int j = 0; j < nd; j++) fy(d[j]) += s * yl(j);
            }
        }, TasksPerThread(4));
    }
    void MultTransAdd (double s, const BaseVector & x, BaseVector & y) const override
    { MultAdd (s, x, y); }
  };

  // exact inverse of a sparse matrix whose graph splits into small components
  inline shared_ptr<BaseMatrix> BlockDiagonalInverse (const SparseMatrix<double> & a)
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
    Array<int> loc(n);
    for (int c = 0; c < ncomp; c++)
      for (int j = 0; j < comps[c].Size(); j++) loc[comps[c][j]] = j;
    auto inv = make_shared<ElementBlockMatrix> (n, Table<int>(comps));
    ParallelFor (ncomp, [&] (size_t c)
      {
        auto b = inv->Block(c);
        b = 0.0;
        for (int i : comps[c])
          {
            auto cols = a.GetRowIndices(i);
            auto vals = a.GetRowValues(i);
            for (int k = 0; k < cols.Size(); k++) b(loc[i], loc[cols[k]]) = vals[k];
          }
        CalcInverse (b);
      });
    return inv;
  }

  // sparse lumped (inverse) mass + U K U^T per dual cell
  class LowRankCellMatrix : public BaseMatrix
  {
    shared_ptr<SparseMatrix<double>> w0;
    Table<int> cells;
    Array<Matrix<>> umat, kmat;
  public:
    LowRankCellMatrix (shared_ptr<SparseMatrix<double>> aw0, Table<int> && acells,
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
      static Timer t("LowRankCellMatrix::MultAdd"); RegionTimer reg(t);
      w0->MultAdd (s, x, y);
      auto fx = x.FV<double>();
      auto fy = y.FV<double>();
      ParallelFor (cells.Size(), [&] (size_t c)
                   {
                     FlatArray<int> J = cells[c];
                     if (J.Size() == 0) return;
                     auto & u = umat[c];
                     LocalHeap & lh = TLHeap();
                     HeapReset hr(lh);
                     FlatVector<> xl(J.Size(), lh), cl(u.Width(), lh), dl(u.Width(), lh);
                     for (int j = 0; j < J.Size(); j++) xl(j) = fx(J[j]);
                     cl = Trans(u) * xl;
                     dl = kmat[c] * cl;
                     xl = u * dl;
                     for (int j = 0; j < J.Size(); j++) fy(J[j]) += s * xl(j);
                   }, TasksPerThread(4));
    }

    void MultTransAdd (double s, const BaseVector & x, BaseVector & y) const override
    { MultAdd (s, x, y); }
  };


  // mass of HCurlDualCells and inverse mass of HCurlPrimalCells,
  // consistent with the weak curl for constant fields
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMasses (shared_ptr<HCurlDualCells> fesE, shared_ptr<HCurlPrimalCells> fesH,
                    bool fixE, bool fixH, double minratio, LocalHeap & lh);

  // 2D: inverse mass of HCurlDualCells, inverse mass and mass of H1PrimalCells,
  // consistent with the weak rot for polynomial fields up to degree = order
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMasses2D (shared_ptr<HCurlDualCells> fesE, shared_ptr<H1PrimalCells> fesH,
                      double rcond_curved, bool dense, LocalHeap & lh);

  // 3D acoustics: inverse mass of HDivDualCells (alt shapes; lumped blocks plus low rank per dual cell,
  // or dense blocks per dual cell), inverse mass and mass of H1PrimalCells
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMassesAcoustic3D (shared_ptr<HDivDualCells> fesV, shared_ptr<H1PrimalCells> fesP,
                              bool dense, LocalHeap & lh);

  // 3D Maxwell, order 1: (E mass, E inverse, H inverse, H mass), cell-wise low rank on the lumped operators;
  // E: dual-cell symmetry/Gram conditions, H: element-wise secant (DFP) update; both via LSQR
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMassesMaxwell3DRD (shared_ptr<HCurlDualCells> fesE, shared_ptr<HCurlPrimalCells> fesH,
                               int iters, double tol, LocalHeap & lh, bool matfree = true);

  // 3D Maxwell, order >= deg: (H inverse, H mass), tet-wise secant update on the lumped H inverse
  // for all div-free polynomial fields up to degree deg (<= 2)
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentHMassSecant (shared_ptr<HCurlPrimalCells> fesH, shared_ptr<HCurlDualCells> fesE,
                         int deg, LocalHeap & lh);

  // same for the E side: (E inverse, E mass), one low-rank update per dual cell (deg <= 2);
  // nat: boundary cells use the fields with p.n = 0 on the boundary planes, else they stay lumped
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentEMassSecant (shared_ptr<HCurlPrimalCells> fesH, shared_ptr<HCurlDualCells> fesE,
                         int deg, bool nat, LocalHeap & lh);
}

#endif
