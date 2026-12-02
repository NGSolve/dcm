#include <python_comp.hpp>
#include "dcs_common.hpp"

#include "h1dualcells.hpp"
//#include "h1dualcells3d.hpp"
#include "h1primalcells.hpp"

#include "hcurldualcells.hpp"
#include "hcurlprimalcells.hpp"

#include "hdivprimalcells.hpp"
#include "hdivdualcells.hpp"
#include "l2cells.hpp"
#include "consistentmass.hpp"

namespace std {
template <typename T, size_t S>
ostream & operator<< (ostream & ost, std::array<T,S> a)
{
  for (auto v : a)
    ost << v << ", ";
  return ost;
}
}

namespace ngcomp
{
  // partner space of the fixed pairing: same mesh, same order
  template <typename T>
  shared_ptr<T> PartnerSpace (shared_ptr<FESpace> fes)
  {
    Flags flags;
    flags.SetFlag ("order", fes->GetOrder());
    auto partner = make_shared<T> (fes->GetMeshAccess(), flags);
    partner->Update();
    partner->FinalizeUpdate();
    return partner;
  }
}

PYBIND11_MODULE(dualcellspaces,m) {
  // import ngsolve such that python base classes are defined
  auto ngs = py::module::import("ngsolve");

  using namespace ngcomp;




  auto h1primalpy = ExportFESpace<H1PrimalCells>(m, "H1PrimalCells"/*, true*/)
      .def("GetIntegrationRules", &H1PrimalCells::GetIntegrationRules, py::arg("fix_lo")=true)
    // .def("Rot", &H1PrimalCells::GetRotOperator, py::arg("dual")=true)
    ;
  m.attr("H1PrimalCells3D") = h1primalpy;

auto h1dualpy = 
  ExportFESpace<H1DualCells>(m, "H1DualCells"/*, true*/)
      .def("GetIntegrationRules", &H1DualCells::GetIntegrationRules, py::arg("fix_lo")=true)
    // .def("Gradient", &H1DualCells::GetGradientOperator2D, py::arg("dual")=true)
    ;
  m.attr("H1DualCells3D") = h1dualpy;

  


  auto hcurlprimalpy = 
    ExportFESpace<HCurlPrimalCells>(m, "HCurlPrimalCells"/*, true*/)
    .def("GetIntegrationRules", &HCurlPrimalCells::GetIntegrationRules, py::arg("fix_lo")=true)
    ;
  m.attr("HCurlPrimalCells3D") = hcurlprimalpy;  

  auto hcurldualpy =
    ExportFESpace<HCurlDualCells>(m, "HCurlDualCells"/*, true*/)
    .def("GetIntegrationRules", &HCurlDualCells::GetIntegrationRules, py::arg("fix_lo")=true)
    .def("GetPotentialSpace", &HCurlDualCells::GetPotentialSpace,
         py::arg("include_central")=false, py::arg("distributional")=false)
    .def("Curl", &HCurlDualCells::GetCurlOperator, py::arg("dual")=true, py::arg("altshapes")=true, py::arg("lumping")=true,
         py::arg("Kronecker")=false)
    // .def("Rot", &HCurlDualCells::GetRotOperator, py::arg("zerobd")=true)
    .def("Gradient", &HCurlDualCells::GetGradientOperator, py::arg("nanocells")=true)
    ;
  m.attr("HCurlDualCells3D") = hcurldualpy;

  

  
  ExportFESpace<HDivPrimalCells>(m, "HDivPrimalCells"/*, true*/)
    .def("GetIntegrationRules", &HDivPrimalCells::GetIntegrationRules, py::arg("fix_lo")=true)
    //.def("ConvertGR2GOperator", &HDivPrimalCells::ConvertGR2GOperator)
    ; 
  auto hdivdualpy = ExportFESpace<HDivDualCells>(m, "HDivDualCells")
    .def("GetIntegrationRules", &HDivDualCells::GetIntegrationRules, py::arg("fix_lo")=true)
    ; 

  py::class_<PotentialFESpace, FESpace, shared_ptr<PotentialFESpace>>(m, "PotentialFESpace")
    .def("GetInnerDofs", &PotentialFESpace::GetInnerDofs)
    ;  

  py::class_<HCurlDualCellsPotential3D, PotentialFESpace, shared_ptr<HCurlDualCellsPotential3D>> (m, "HCurlDualCellsPotential3D")
    ;

  ExportFESpace<L2Cells> (m, "L2Cells")
    ;

  
  
  m.def("GetIntegrationRules", [](int order, bool innerfacets)
  {
    if (!innerfacets)
      return GetIntegrationRules(order);
    else
      return GetIntegrationRulesInnerFacets(order);
  }, py::arg("order"), py::arg("innerfacets")=false);
  
  m.def("ConsistentMasses", [](shared_ptr<HCurlDualCells> fesE, shared_ptr<HCurlPrimalCells> fesH, bool fixE, bool fixH, double minratio)
  {
    LocalHeap lh(200*1000*1000, "consistentmasses");
    auto [me, wh, mei] = ConsistentMasses (fesE, fesH, fixE, fixH, minratio, lh);
    return py::make_tuple (me, wh);
  }, py::arg("fesE"), py::arg("fesH"), py::arg("fixE")=true, py::arg("fixH")=true, py::arg("minratio")=0.5,
    "mass of fesE and inverse mass of fesH, consistent with the weak curl for constants");

  m.def("ConsistentMasses", [](shared_ptr<HCurlDualCells> fesE, shared_ptr<H1PrimalCells> fesH, double rcond_curved, bool dense)
  {
    LocalHeap lh(100*1000*1000, "consistentmasses2d");
    auto [w, minv, mass, me] = ConsistentMasses2D (fesE, fesH, rcond_curved, dense, lh);
    return py::make_tuple (w, minv, mass);
  }, py::arg("fesE"), py::arg("fesH"), py::arg("rcond_curved")=1e-2, py::arg("dense")=false,
    "2D: inverse mass of fesE, inverse mass and mass of fesH (H1PrimalCells), consistent for polynomial fields up to degree = order");

  m.def("ConsistentMasses", [](shared_ptr<HDivDualCells> fesV, shared_ptr<H1PrimalCells> fesP, bool dense)
  {
    LocalHeap lh(200*1000*1000, "consistentmasses3dac");
    auto [w, minv, mass, mv] = ConsistentMassesAcoustic3D (fesV, fesP, dense, lh);
    return py::make_tuple (w, minv, mass);
  }, py::arg("fesV"), py::arg("fesP"), py::arg("dense")=false,
    "3D acoustics: inverse mass of fesV (HDivDualCells, alt shapes), inverse mass and mass of fesP (H1PrimalCells), consistent for gradient fields up to degree = order");

  m.def("ConsistentMassesRD", [](shared_ptr<HCurlDualCells> fesE, shared_ptr<HCurlPrimalCells> fesH, int iters, double tol, bool matfree)
  {
    LocalHeap lh(200*1000*1000, "consistentmassesrd");
    auto [me, mei, wh, mh] = ConsistentMassesMaxwell3DRD (fesE, fesH, iters, tol, lh, matfree);
    return py::make_tuple (me, mei, wh, mh);
  }, py::arg("fesE"), py::arg("fesH"), py::arg("iters")=4000, py::arg("tol")=1e-8, py::arg("matfree")=true,
    "3D, order 1: (mass of fesE, inverse mass of fesE, inverse mass of fesH, mass of fesH), dual-cell conditions + low rank; "
    "matfree: the inverses evaluate the nodal interpolants of the fields from the element geometry instead of storing them");

  auto notavail = [] (string what) { throw Exception ("ConsistentMass: " + what + " is not available"); };

  hcurldualpy.def("ConsistentMass", [notavail](shared_ptr<HCurlDualCells> self, bool inverse,
                                               double rcond_curved, bool dense, bool fixE, bool fixH, double minratio,
                                               string method, int iters, double tol, int deg, string bnd) -> shared_ptr<BaseMatrix>
  {
    if (method != "nodeblock" && method != "rd" && method != "hsecant") throw Exception ("ConsistentMass: unknown method " + method);
    if (bnd != "nat" && bnd != "lumped") throw Exception ("ConsistentMass: unknown bnd " + bnd);
    if (method == "hsecant")
      {
        if (self->GetMeshAccess()->GetDimension() != 3) notavail ("method 'hsecant' in 2D");
        LocalHeap lh(1000*1000*1000, "consistentmass");
        auto res = ConsistentEMassSecant (PartnerSpace<HCurlPrimalCells>(self), self, deg, bnd == "nat", lh);
        return inverse ? get<0>(res) : get<1>(res);
      }
    if (self->GetMeshAccess()->GetDimension() == 2)
      {
        if (method == "rd") notavail ("method 'rd' in 2D");
        LocalHeap lh(100*1000*1000, "consistentmass");
        auto res = ConsistentMasses2D (self, PartnerSpace<H1PrimalCells>(self), rcond_curved, dense, lh);
        return inverse ? get<0>(res) : get<3>(res);
      }
    LocalHeap lh(200*1000*1000, "consistentmass");
    if (method == "rd")
      {
        auto res = ConsistentMassesMaxwell3DRD (self, PartnerSpace<HCurlPrimalCells>(self), iters, tol, lh);
        return inverse ? get<1>(res) : get<0>(res);
      }
    auto res = ConsistentMasses (self, PartnerSpace<HCurlPrimalCells>(self), fixE, fixH, minratio, lh);
    return inverse ? get<2>(res) : get<0>(res);
  }, py::arg("inverse")=false, py::arg("rcond_curved")=1e-2, py::arg("dense")=false, py::arg("fixE")=true, py::arg("fixH")=true, py::arg("minratio")=0.5,
    py::arg("method")="nodeblock", py::arg("iters")=4000, py::arg("tol")=1e-8, py::arg("deg")=-1, py::arg("bnd")="nat",
    "consistent (inverse) mass; partner space (2D: H1PrimalCells, 3D: HCurlPrimalCells, same order) is created internally; "
    "3D method: 'nodeblock' (default), 'rd' (order 1, dual-cell conditions + low rank, LSQR with iters/tol) "
    "or 'hsecant' (dual-cell secant update with div-free fields up to degree deg, -1: 1, max 2; bnd='nat': boundary cells use fields with p.n=0 on the boundary planes, 'lumped': boundary cells stay lumped)");

  hcurlprimalpy.def("ConsistentMass", [notavail](shared_ptr<HCurlPrimalCells> self, bool inverse,
                                                 bool fixE, bool fixH, double minratio,
                                                 string method, int iters, double tol, int deg) -> shared_ptr<BaseMatrix>
  {
    if (method != "nodeblock" && method != "rd" && method != "hsecant") throw Exception ("ConsistentMass: unknown method " + method);
    if (self->GetMeshAccess()->GetDimension() != 3) notavail ("HCurlPrimalCells in 2D");
    LocalHeap lh(200*1000*1000, "consistentmass");
    if (method == "hsecant")
      {
        auto res = ConsistentHMassSecant (self, PartnerSpace<HCurlDualCells>(self), deg, lh);
        return inverse ? get<0>(res) : get<1>(res);
      }
    if (method == "rd")
      {
        auto res = ConsistentMassesMaxwell3DRD (PartnerSpace<HCurlDualCells>(self), self, iters, tol, lh);
        return inverse ? get<2>(res) : get<3>(res);
      }
    if (!inverse) notavail ("the mass of HCurlPrimalCells (use inverse=True, or method='rd')");
    return get<1> (ConsistentMasses (PartnerSpace<HCurlDualCells>(self), self, fixE, fixH, minratio, lh));
  }, py::arg("inverse")=false, py::arg("fixE")=true, py::arg("fixH")=true, py::arg("minratio")=0.5,
    py::arg("method")="nodeblock", py::arg("iters")=4000, py::arg("tol")=1e-8, py::arg("deg")=-1,
    "3D: consistent (inverse) mass; partner space HCurlDualCells (same order) is created internally; "
    "method 'rd' (order 1) also provides the mass; method 'hsecant': tet-wise secant update, "
    "div-free fields up to degree deg (-1: order, max 2)");

  h1primalpy.def("ConsistentMass", [](shared_ptr<H1PrimalCells> self, bool inverse,
                                      double rcond_curved, bool dense) -> shared_ptr<BaseMatrix>
  {
    if (self->GetMeshAccess()->GetDimension() == 2)
      {
        LocalHeap lh(100*1000*1000, "consistentmass");
        auto res = ConsistentMasses2D (PartnerSpace<HCurlDualCells>(self), self, rcond_curved, dense, lh);
        return inverse ? get<1>(res) : get<2>(res);
      }
    LocalHeap lh(200*1000*1000, "consistentmass");
    auto res = ConsistentMassesAcoustic3D (PartnerSpace<HDivDualCells>(self), self, dense, lh);
    return inverse ? get<1>(res) : get<2>(res);
  }, py::arg("inverse")=false, py::arg("rcond_curved")=1e-2, py::arg("dense")=false,
    "consistent (inverse) mass; partner space (2D: HCurlDualCells, 3D: HDivDualCells, same order) is created internally");

  hdivdualpy.def("ConsistentMass", [notavail](shared_ptr<HDivDualCells> self, bool inverse, double rcond_curved, bool dense) -> shared_ptr<BaseMatrix>
  {
    if (self->GetMeshAccess()->GetDimension() == 2)
      {
        // 2D: shape i = -rot90 of HCurlDualCells shape i, so the masses coincide
        LocalHeap lh(100*1000*1000, "consistentmass");
        auto fesE = PartnerSpace<HCurlDualCells>(self);
        if (fesE->GetNDof() != self->GetNDof()) throw Exception ("ConsistentMass: HDivDualCells and HCurlDualCells numbering differ");
        auto res = ConsistentMasses2D (fesE, PartnerSpace<H1PrimalCells>(self), rcond_curved, dense, lh);
        return inverse ? get<0>(res) : get<3>(res);
      }
    LocalHeap lh(200*1000*1000, "consistentmass");
    auto res = ConsistentMassesAcoustic3D (self, PartnerSpace<H1PrimalCells>(self), dense, lh);
    return inverse ? get<0>(res) : get<3>(res);
  }, py::arg("inverse")=false, py::arg("rcond_curved")=1e-2, py::arg("dense")=false,
    "3D: consistent inverse mass (alt shapes); partner space H1PrimalCells (same order) is created internally");

  m.def("GetWebGuiPoints", &GetWebGuiPoints);

  m.def("MicroJacobiDet", [](int dim) -> shared_ptr<CoefficientFunction>
        {
          switch (dim)
            {
            case 2:
              return make_shared<MicroJacobiDet<2>> ();
            case 3:
              return make_shared<MicroJacobiDet<3>> ();              
            }
          return nullptr;
        });

  m.def("MicroJacobi", [](int dim) -> shared_ptr<CoefficientFunction>
        {
          switch (dim)
            {
            case 2:
              return make_shared<MicroJacobi<2>> ();
            case 3:
              return make_shared<MicroJacobi<3>> ();              
            }
          return nullptr;
        });

  

  
  ExportArray<std::array<int,2>>(m);
  ExportArray<std::array<int,4>>(m);
  ExportArray<std::array<int,8>>(m);
  ExportTable<std::array<int,2>>(m);
  ExportTable<std::array<int,4>>(m);
  ExportTable<std::array<int,8>>(m);
  //Nanocells legacy
  m.def("GetMicroCellPoints", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            case ET_TRIG:
              {
                //issue with Array<array<int,len>>
                //return GetMicroCellPoints<ET_TRIG> (order, dual);
                auto [pnts, inds, num] = GetMicroCellPoints<ET_TRIG> (order, dual);
                std::vector<array<int,3>> i2;
                for (auto ind : inds)
                  i2.push_back(ind);
                std::vector<Vec<2>> p2;
                for (auto p : pnts)
                  p2.push_back(p);
                // return tuple(p2, i2, num);
                return tuple(py::cast(p2), py::cast(i2), py::cast(num));
              }
            case ET_TET:
              {
                //issue with Array<array<int,len>>
                //return GetMicroCellPoints<ET_TRIG> (order, dual);
                auto [pnts, inds, num] = GetMicroCellPoints<ET_TET> (order, dual);
                std::vector<array<int,4>> i2;
                for (auto ind : inds)
                  i2.push_back(ind);
                std::vector<Vec<3>> p2;
                for (auto p : pnts)
                  p2.push_back(p);
                return tuple(py::cast(p2), py::cast(i2), py::cast(num));                
              }
            default:
              throw Exception("MicroCellPoints not available for "+ToString(type));
            }
        });

  
  
  m.def("GetMicroCellEdges", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            case ET_TRIG:
              {
                auto [edges, num] = GetMicroCellEdges<ET_TRIG> (order, dual);
                return make_tuple(std::move(edges), num);
              }
            case ET_TET:
              {
                auto [edges, num] = GetMicroCellEdges<ET_TET> (order, dual);
                return make_tuple(std::move(edges), num);
              }
            default:
              throw Exception("MicroCellEdges not available for "+ToString(type));
            }
        });

  m.def("GetMicroCellFaces", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            case ET_TRIG:
              {
                return GetMicroCellFaces<ET_TRIG> (order, dual);
              }
            case ET_TET:
              {
                return GetMicroCellFaces<ET_TET> (order, dual);
              }
            default:
              throw Exception("MicroCellFaces not available for "+ToString(type));
            }
        });
  
  m.def("GetMicroCellFaceBoundaries", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            case ET_TRIG:
              {
                return GetMicroCellFaceBoundaries<ET_TRIG> (order, dual);
              }
            case ET_TET:
              {
                return GetMicroCellFaceBoundaries<ET_TET> (order, dual);
              }
            default:
              throw Exception("MicroCellFaceBoundaries not available for "+ToString(type));
            }
        });
  ngs.attr("_add_flags_doc")(m);



  //Nanocell new
  m.def("GetNanoPoints", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            case ET_TRIG:
              {
                //issue with Array<array<int,len>>
                //return GetMicroCellPoints<ET_TRIG> (order, dual);
                auto [pnts, inds, num] = GetNanoPoints<ET_TRIG> (order, dual);
                std::vector<array<int,3>> i2;
                for (auto ind : inds)
                  i2.push_back(ind);
                std::vector<Vec<2>> p2;
                for (auto p : pnts)
                  p2.push_back(p);
                // return tuple(p2, i2, num);
                return tuple(py::cast(p2), py::cast(i2), py::cast(num));
              }
            case ET_TET:
              {
                //issue with Array<array<int,len>>
                //return GetMicroCellPoints<ET_TRIG> (order, dual);
                auto [pnts, inds, num] = GetNanoPoints<ET_TET> (order, dual);
                std::vector<array<int,4>> i2;
                for (auto ind : inds)
                  i2.push_back(ind);
                std::vector<Vec<3>> p2;
                for (auto p : pnts)
                  p2.push_back(p);
                return tuple(py::cast(p2), py::cast(i2), py::cast(num));                
              }
            default:
              throw Exception("NanoPoints not available for "+ToString(type));
            }
        });

  m.def("GetNanoEdges", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            case ET_TRIG:
              {
                auto [edges, num] = GetNanoEdges<ET_TRIG> (order, dual);
                return make_tuple(std::move(edges), num);
              }
            case ET_TET:
              {
                auto [edges, num] = GetNanoEdges<ET_TET> (order, dual);
                return make_tuple(std::move(edges), num);
              }
            default:
              throw Exception("NanoEdges not available for "+ToString(type));
            }
        });
  m.def("GetNanoFaces", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            case ET_TRIG:
              {
                auto [faces, num] = GetNanoFaces<ET_TRIG> (order, dual);
                return make_tuple(std::move(faces), num);
              }
            /*case ET_TET:
              {
                auto [edges, num] = GetNanoFaces<ET_TET> (order, dual);
                return make_tuple(std::move(edges), num);
              }*/
            default:
              throw Exception("NanoFaces not available for "+ToString(type));
            }
        });
  m.def("GetNanoCells", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            /*
            case ET_TRIG:
              {
                auto [edges, num] = GetNanoCells<ET_TRIG> (order, dual);
                return make_tuple(std::move(edges), num);
              }
            case ET_TET:
              {
                auto [edges, num] = GetNanoCells<ET_TET> (order, dual);
                return make_tuple(std::move(edges), num);
              }
              */
            default:
              throw Exception("NanoCells not available for "+ToString(type));
            }
        });

  m.def("GetNanoLines", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            
            case ET_TRIG:
              {
                auto [lines, line_ends] = GetNanoLines<ET_TRIG> (order, dual);
                std::vector<array<int,2>> i2;
                for (auto ind : line_ends)
                  i2.push_back(ind);
                return tuple(std::move(lines), py::cast(i2));
                //return tuple(py::cast(i2));
              }
            case ET_TET:
              {
                auto [lines, line_ends] = GetNanoLines<ET_TET> (order, dual);
                std::vector<array<int,2>> i2;
                for (auto ind : line_ends)
                  i2.push_back(ind);
                return tuple(std::move(lines), py::cast(i2));
                //return tuple(py::cast(i2));
              }
            default:
              throw Exception("NanoLines not available for "+ToString(type));
            }
        });
  m.def("GetNanoSurfaces", [](ELEMENT_TYPE type, int order, bool dual)
        {
          switch (type)
            {
            
            case ET_TRIG:
              {
                auto [lines, line_ends] = GetNanoSurfaces<ET_TRIG> (order, dual);
                return make_tuple(std::move(lines), std::move(line_ends));
                //return tuple(py::cast(i2));
              }
              /*
            case ET_TET:
              {
                auto [lines, line_ends] = GetNanoSurfaces<ET_TET> (order, dual);
                return make_tuple(std::move(lines), std::move(line_ends));
                //return tuple(py::cast(i2));
              }
              */
            default:
              throw Exception("NanoLines not available for "+ToString(type));
            }
        });
}

