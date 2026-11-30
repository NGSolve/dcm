#ifndef FILE_CONSISTENTMASS
#define FILE_CONSISTENTMASS

namespace ngcomp
{
  class HCurlDualCells;
  class HCurlPrimalCells;
  class H1PrimalCells;
  class HDivDualCells;

  // mass of HCurlDualCells and inverse mass of HCurlPrimalCells,
  // consistent with the weak curl for constant fields
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMasses (shared_ptr<HCurlDualCells> fesE, shared_ptr<HCurlPrimalCells> fesH,
                    bool fixE, bool fixH, double minratio, LocalHeap & lh);

  // 2D: inverse mass of HCurlDualCells, inverse mass and mass of H1PrimalCells,
  // consistent with the weak rot for polynomial fields up to degree = order
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMasses2D (shared_ptr<HCurlDualCells> fesE, shared_ptr<H1PrimalCells> fesH,
                      double rcond_curved, LocalHeap & lh);

  // 3D acoustics: inverse mass of HDivDualCells (alt shapes; lumped blocks plus low rank per dual cell,
  // or dense blocks per dual cell), inverse mass and mass of H1PrimalCells
  tuple<shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>, shared_ptr<BaseMatrix>>
  ConsistentMassesAcoustic3D (shared_ptr<HDivDualCells> fesV, shared_ptr<H1PrimalCells> fesP,
                              bool dense, LocalHeap & lh);
}

#endif
