#ifndef SCREAM_RRTMGP_EAM_CLOUD_OPTICS_HPP
#define SCREAM_RRTMGP_EAM_CLOUD_OPTICS_HPP

#include <utility>
#include "cpp/rrtmgp_const.h"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>

namespace scream {
namespace rrtmgp {

/*
 * EAM (and SCREAMv0) cloud optics, ported from
 * components/eam/src/physics/rrtmgp/cloud_rad_props.F90 and cam_optics.F90:
 *
 *  - Liquid ("gammadist"): Mie optics tabulated over the cloud droplet gamma size
 *    distribution parameters (mu, lambda) predicted by P3, read from e.g.
 *    atm/cam/physprops/F_nwvl200_mu20_lam50_res64_t298_c080428.nc.
 *    Interpolation is linear in mu, then linear in lambda on the mu-interpolated
 *    lambda grid, with values clamped at the table boundaries (EAM's
 *    extrap_method_bndry). The tabulated k_ext/k_abs are divided by 997.0449
 *    (m2/m3 -> m2/kg), as EAM does.
 *  - Ice ("mitchell"): Mitchell optics tabulated over ice effective DIAMETER, read
 *    from e.g. atm/cam/physprops/iceoptics_c080917.nc, with dei = 2*rei and linear
 *    interpolation clamped at the table boundaries.
 *  - Where cloud fraction < 1e-4, EAM's P3 interface replaces mu, lambda and dei with
 *    "convective" defaults (mucon, (mucon+1)/dcon, deicon); this is reproduced here.
 *
 * Both tables are stored in RRTMG SW band order (the 820-2600 cm-1 band last); the
 * SW bands are reordered to RRTMGP order at load time, and the reordering is verified
 * against the RRTMGP band limits using the mid-band wavelengths in the liquid file.
 *
 * Water paths passed in are in-cloud and in g/m2 (as for the RRTMGP LUT optics), so the
 * tables are converted from m2/kg to m2/g at load time.
 */
template <typename RealT, typename LayoutT, typename DeviceT>
struct EamCloudOpticsK {
  template <typename T> using view_t  = Kokkos::View<T, LayoutT, DeviceT>;
  template <typename T> using hview_t = Kokkos::View<T, LayoutT, Kokkos::HostSpace>;
  using exe_space_t = typename DeviceT::execution_space;

  // Constants from EAM's P3 interface (micro_p3_interface.F90)
  static constexpr RealT mucon  = 5.3;      // convective droplet size distribution shape parameter
  static constexpr RealT dcon   = 25.e-6;   // convective droplet size distribution effective radius [m]
  static constexpr RealT deicon = 50.;      // convective ice effective diameter [um]
  static constexpr RealT min_cldfrac = 1.e-4;
  static constexpr RealT min_path    = 1.e-80;

  // Liquid tables: (nmu), (nmu,nlam), (nmu,nlam,nband)
  view_t<RealT*>   mu_grid;
  view_t<RealT**>  lam_grid;
  view_t<RealT***> liq_ext_sw, liq_ssa_sw, liq_asy_sw, liq_abs_lw;
  // Ice tables: (nd), (nd,nband)
  view_t<RealT*>   dei_grid;
  view_t<RealT**>  ice_ext_sw, ice_ssa_sw, ice_asy_sw, ice_abs_lw;

  int nmu = 0, nlam = 0, nd = 0, nswbands = 0, nlwbands = 0;

  // ------------------------------------------------------------------------------------
  // Loading
  // ------------------------------------------------------------------------------------
  // sw_band_lims/lw_band_lims are the RRTMGP (gas optics) band limits [cm-1], shape (2,nband)
  template <typename BandLimsT>
  void load(const std::string& liq_file, const std::string& ice_file,
            const BandLimsT& sw_band_lims, const BandLimsT& lw_band_lims)
  {
    auto sw_lims = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), sw_band_lims);
    auto lw_lims = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), lw_band_lims);
    nswbands = sw_lims.extent(1);
    nlwbands = lw_lims.extent(1);

    // ---- Liquid
    conv::SimpleNetCDF io;
    io.open(liq_file, conv::NETCDF_MODE_READ);
    nmu  = io.getDimSize("mu");
    nlam = io.getDimSize("lambda_scale");
    require(int(io.getDimSize("sw_band")) == nswbands, "liquid optics file: number of SW bands does not match RRTMGP");
    require(int(io.getDimSize("lw_band")) == nlwbands, "liquid optics file: number of LW bands does not match RRTMGP");
    hview_t<RealT*>   h_mu("mu", nmu);
    hview_t<RealT**>  h_lam("lambda", nmu, nlam);
    hview_t<RealT***> h_ext("k_ext_sw", nmu, nlam, nswbands), h_ssa("ssa_sw", nmu, nlam, nswbands),
                      h_asy("asm_sw", nmu, nlam, nswbands), h_abs("k_abs_lw", nmu, nlam, nlwbands);
    hview_t<RealT*>   h_mid_sw("mid_wvl_sw_band", nswbands), h_mid_lw("mid_wvl_lw_band", nlwbands);
    io.read(h_mu, "mu");
    io.read(h_lam, "lambda");
    io.read(h_ext, "k_ext_sw");
    io.read(h_ssa, "ssa_sw");
    io.read(h_asy, "asm_sw");
    io.read(h_abs, "k_abs_lw");
    io.read(h_mid_sw, "mid_wvl_sw_band");
    io.read(h_mid_lw, "mid_wvl_lw_band");
    io.close();

    // ---- Ice
    io.open(ice_file, conv::NETCDF_MODE_READ);
    nd = io.getDimSize("d_eff");
    require(int(io.getDimSize("sw_band")) == nswbands, "ice optics file: number of SW bands does not match RRTMGP");
    require(int(io.getDimSize("lw_band")) == nlwbands, "ice optics file: number of LW bands does not match RRTMGP");
    hview_t<RealT*>  h_d("d_eff", nd);
    hview_t<RealT**> h_iext("sw_ext", nd, nswbands), h_issa("sw_ssa", nd, nswbands),
                     h_iasy("sw_asm", nd, nswbands), h_iabs("lw_abs", nd, nlwbands);
    io.read(h_d, "d_eff");
    io.read(h_iext, "sw_ext");
    io.read(h_issa, "sw_ssa");
    io.read(h_iasy, "sw_asm");
    io.read(h_iabs, "lw_abs");
    io.close();

    // ---- The lambda grid in the EAM table is stored in decreasing order (EAM's lininterp
    //      accepts either direction). Our interpolation assumes increasing grids, so flip the
    //      lambda axis of the grid and of every liquid table if needed.
    if (nlam > 1 && h_lam(0,1) < h_lam(0,0)) {
      auto flip2 = [&](hview_t<RealT**> v) {
        for (int m = 0; m < nmu; ++m)
          for (int l = 0; l < nlam/2; ++l) std::swap(v(m,l), v(m,nlam-1-l));
      };
      auto flip3 = [&](hview_t<RealT***> v) {
        for (int m = 0; m < nmu; ++m)
          for (int l = 0; l < nlam/2; ++l)
            for (int b = 0; b < int(v.extent(2)); ++b) std::swap(v(m,l,b), v(m,nlam-1-l,b));
      };
      flip2(h_lam); flip3(h_ext); flip3(h_ssa); flip3(h_asy); flip3(h_abs);
    }

    // ---- Sanity checks on grids (interpolation assumes increasing grids)
    for (int i = 1; i < nmu; ++i) require(h_mu(i) > h_mu(i-1), "liquid optics: mu grid not increasing");
    for (int m = 0; m < nmu; ++m)
      for (int l = 1; l < nlam; ++l) require(h_lam(m,l) > h_lam(m,l-1), "liquid optics: lambda grid not increasing");
    for (int i = 1; i < nd; ++i) require(h_d(i) > h_d(i-1), "ice optics: d_eff grid not increasing");

    // ---- SW band reordering, RRTMG -> RRTMGP. RRTMGP band j holds RRTMG band rrtmg_band(j).
    // Same mapping as EAM's rrtmg_to_rrtmgp_swbands = (/14,1,2,...,13/) (1-based).
    std::vector<int> rrtmg_band(nswbands);
    for (int j = 0; j < nswbands; ++j) rrtmg_band[j] = (j == 0) ? nswbands-1 : j-1;
    for (int j = 0; j < nswbands; ++j) {
      const RealT wvn_mid = 1.e-2 / h_mid_sw(rrtmg_band[j]);   // m -> cm-1
      if (!(wvn_mid >= sw_lims(0,j) && wvn_mid <= sw_lims(1,j))) {
        std::ostringstream ss;
        ss << "EAM cloud optics: SW band order check failed for RRTMGP band " << j
           << " [" << sw_lims(0,j) << ", " << sw_lims(1,j) << "] cm-1: table band "
           << rrtmg_band[j] << " has mid-band wavenumber " << wvn_mid << " cm-1";
        throw std::runtime_error(ss.str());
      }
    }
    for (int j = 0; j < nlwbands; ++j) {
      const RealT wvn_mid = 1.e-2 / h_mid_lw(j);
      if (!(wvn_mid >= lw_lims(0,j) && wvn_mid <= lw_lims(1,j))) {
        std::ostringstream ss;
        ss << "EAM cloud optics: LW band order check failed for RRTMGP band " << j
           << " [" << lw_lims(0,j) << ", " << lw_lims(1,j) << "] cm-1: table mid-band wavenumber " << wvn_mid;
        throw std::runtime_error(ss.str());
      }
    }

    // ---- Unit conversions:
    //  liquid k_ext/k_abs are per volume of water: /997.0449 -> m2/kg (as in EAM)
    //  all extinction/absorption m2/kg -> m2/g, since water paths here are in g/m2
    const RealT liq_fac = 1.0 / 997.0449 * 1.e-3;
    const RealT ice_fac = 1.e-3;

    hview_t<RealT***> o_ext("liq_ext_sw", nmu, nlam, nswbands), o_ssa("liq_ssa_sw", nmu, nlam, nswbands),
                      o_asy("liq_asy_sw", nmu, nlam, nswbands), o_abs("liq_abs_lw", nmu, nlam, nlwbands);
    for (int m = 0; m < nmu; ++m) {
      for (int l = 0; l < nlam; ++l) {
        for (int j = 0; j < nswbands; ++j) {
          const int b = rrtmg_band[j];
          o_ext(m,l,j) = h_ext(m,l,b) * liq_fac;
          o_ssa(m,l,j) = h_ssa(m,l,b);
          o_asy(m,l,j) = h_asy(m,l,b);
        }
        for (int j = 0; j < nlwbands; ++j) o_abs(m,l,j) = h_abs(m,l,j) * liq_fac;
      }
    }
    hview_t<RealT**> oi_ext("ice_ext_sw", nd, nswbands), oi_ssa("ice_ssa_sw", nd, nswbands),
                     oi_asy("ice_asy_sw", nd, nswbands), oi_abs("ice_abs_lw", nd, nlwbands);
    for (int i = 0; i < nd; ++i) {
      for (int j = 0; j < nswbands; ++j) {
        const int b = rrtmg_band[j];
        oi_ext(i,j) = h_iext(i,b) * ice_fac;
        oi_ssa(i,j) = h_issa(i,b);
        oi_asy(i,j) = h_iasy(i,b);
      }
      for (int j = 0; j < nlwbands; ++j) oi_abs(i,j) = h_iabs(i,j) * ice_fac;
    }

    // ---- Copy to device
    mu_grid    = to_device(h_mu);
    lam_grid   = to_device(h_lam);
    liq_ext_sw = to_device(o_ext);
    liq_ssa_sw = to_device(o_ssa);
    liq_asy_sw = to_device(o_asy);
    liq_abs_lw = to_device(o_abs);
    dei_grid   = to_device(h_d);
    ice_ext_sw = to_device(oi_ext);
    ice_ssa_sw = to_device(oi_ssa);
    ice_asy_sw = to_device(oi_asy);
    ice_abs_lw = to_device(oi_abs);
  }

  void finalize() {
    mu_grid = {}; lam_grid = {}; dei_grid = {};
    liq_ext_sw = {}; liq_ssa_sw = {}; liq_asy_sw = {}; liq_abs_lw = {};
    ice_ext_sw = {}; ice_ssa_sw = {}; ice_asy_sw = {}; ice_abs_lw = {};
  }

  // ------------------------------------------------------------------------------------
  // Interpolation helpers (device)
  // ------------------------------------------------------------------------------------
  // Find j, w such that value ~ (1-w)*f(j) + w*f(j+1) on an increasing grid g(0..n-1),
  // clamping to the end points outside the grid (EAM's extrap_method_bndry).
  template <typename GridF>
  KOKKOS_INLINE_FUNCTION
  static void weights(const GridF& g, const int n, const RealT x, int& j, RealT& w) {
    if (x <= g(0))   { j = 0;   w = 0; return; }
    if (x >= g(n-1)) { j = n-2; w = 1; return; }
    int lo = 0, hi = n-1;          // invariant: g(lo) <= x < g(hi)
    while (hi - lo > 1) {
      const int mid = (lo + hi) / 2;
      if (g(mid) <= x) lo = mid; else hi = mid;
    }
    j = lo;
    w = (x - g(lo)) / (g(lo+1) - g(lo));
  }

  // Liquid (mu, lambda) weights. The lambda grid depends on mu: interpolate the lambda grid
  // in mu first, then locate lamc on the interpolated grid (EAM get_mu_lambda_weights).
  KOKKOS_INLINE_FUNCTION
  void liq_weights(const RealT mu, const RealT lamc, int& jm, RealT& wm, int& jl, RealT& wl) const {
    weights(mu_grid, nmu, mu, jm, wm);
    const auto lg = lam_grid;
    const int jm0 = jm;
    const RealT wm0 = wm;
    auto lam_interp = [&] (const int l) { return (1-wm0)*lg(jm0,l) + wm0*lg(jm0+1,l); };
    weights(lam_interp, nlam, lamc, jl, wl);
  }

  template <typename TableT>
  KOKKOS_INLINE_FUNCTION
  static RealT bilin(const TableT& t, const int jm, const RealT wm, const int jl, const RealT wl, const int b) {
    return (1-wm)*((1-wl)*t(jm  ,jl,b) + wl*t(jm  ,jl+1,b))
         +    wm *((1-wl)*t(jm+1,jl,b) + wl*t(jm+1,jl+1,b));
  }

  template <typename TableT>
  KOKKOS_INLINE_FUNCTION
  static RealT lin(const TableT& t, const int j, const RealT w, const int b) {
    return (1-w)*t(j,b) + w*t(j+1,b);
  }

  // ------------------------------------------------------------------------------------
  // Optics (device)
  // lwp, iwp: in-cloud water paths [g/m2]; mu_c [-], lamc [1/m]: P3 droplet PSD parameters;
  // rei: ice effective radius [um]; cldfrac: cloud fraction used to compute in-cloud paths.
  // ------------------------------------------------------------------------------------
  template <typename LwpT, typename MuT, typename ReiT, typename CldT, typename TauT>
  void compute_sw(const int ncol, const int nlay,
                  const LwpT& lwp, const LwpT& iwp, const MuT& mu_c, const MuT& lamc,
                  const ReiT& rei, const CldT& cldfrac,
                  const TauT& tau, const TauT& ssa, const TauT& g) const
  {
    const auto self = *this;
    const int nbnd = nswbands;
    Kokkos::parallel_for("eam_cloud_optics_sw", Kokkos::RangePolicy<exe_space_t>(0, ncol*nlay),
                         KOKKOS_LAMBDA (const int idx) {
      const int icol = idx / nlay;
      const int ilay = idx % nlay;
      RealT mu, lam, dei;
      self.state(cldfrac(icol,ilay), mu_c(icol,ilay), lamc(icol,ilay), rei(icol,ilay), mu, lam, dei);
      const bool has_liq = lam > 0 && lwp(icol,ilay) >= min_path;
      const bool has_ice = dei > 0 && iwp(icol,ilay) >= min_path;
      int jm = 0, jl = 0, jd = 0;
      RealT wm = 0, wl = 0, wd = 0;
      if (has_liq) self.liq_weights(mu, lam, jm, wm, jl, wl);
      if (has_ice) weights(self.dei_grid, self.nd, dei, jd, wd);
      for (int b = 0; b < nbnd; ++b) {
        RealT t = 0, ts = 0, tsg = 0;
        if (has_liq) {
          const RealT tl = lwp(icol,ilay) * bilin(self.liq_ext_sw, jm, wm, jl, wl, b);
          const RealT tsl = tl * bilin(self.liq_ssa_sw, jm, wm, jl, wl, b);
          t += tl; ts += tsl; tsg += tsl * bilin(self.liq_asy_sw, jm, wm, jl, wl, b);
        }
        if (has_ice) {
          const RealT ti = iwp(icol,ilay) * lin(self.ice_ext_sw, jd, wd, b);
          const RealT tsi = ti * lin(self.ice_ssa_sw, jd, wd, b);
          t += ti; ts += tsi; tsg += tsi * lin(self.ice_asy_sw, jd, wd, b);
        }
        tau(icol,ilay,b) = t;
        ssa(icol,ilay,b) = t  > 0 ? ts  / t  : 0;
        g  (icol,ilay,b) = ts > 0 ? tsg / ts : 0;
      }
    });
  }

  // LW: absorption optical depth
  template <typename LwpT, typename MuT, typename ReiT, typename CldT, typename TauT>
  void compute_lw(const int ncol, const int nlay,
                  const LwpT& lwp, const LwpT& iwp, const MuT& mu_c, const MuT& lamc,
                  const ReiT& rei, const CldT& cldfrac, const TauT& tau) const
  {
    const auto self = *this;
    const int nbnd = nlwbands;
    Kokkos::parallel_for("eam_cloud_optics_lw", Kokkos::RangePolicy<exe_space_t>(0, ncol*nlay),
                         KOKKOS_LAMBDA (const int idx) {
      const int icol = idx / nlay;
      const int ilay = idx % nlay;
      RealT mu, lam, dei;
      self.state(cldfrac(icol,ilay), mu_c(icol,ilay), lamc(icol,ilay), rei(icol,ilay), mu, lam, dei);
      const bool has_liq = lam > 0 && lwp(icol,ilay) >= min_path;
      const bool has_ice = dei > 0 && iwp(icol,ilay) >= min_path;
      int jm = 0, jl = 0, jd = 0;
      RealT wm = 0, wl = 0, wd = 0;
      if (has_liq) self.liq_weights(mu, lam, jm, wm, jl, wl);
      if (has_ice) weights(self.dei_grid, self.nd, dei, jd, wd);
      for (int b = 0; b < nbnd; ++b) {
        RealT t = 0;
        if (has_liq) t += lwp(icol,ilay) * bilin(self.liq_abs_lw, jm, wm, jl, wl, b);
        if (has_ice) t += iwp(icol,ilay) * lin(self.ice_abs_lw, jd, wd, b);
        tau(icol,ilay,b) = t;
      }
    });
  }

  // Microphysical state used for optics, including EAM's low-cloud-fraction defaults
  KOKKOS_INLINE_FUNCTION
  void state(const RealT cld, const RealT mu_in, const RealT lam_in, const RealT rei_in,
             RealT& mu, RealT& lam, RealT& dei) const {
    if (cld < min_cldfrac) {
      mu  = mucon;
      lam = (mucon + 1) / dcon;
      dei = deicon;
    } else {
      mu  = mu_in;
      lam = lam_in;
      dei = 2 * rei_in;
    }
  }

private:
  static void require(const bool cond, const std::string& msg) {
    if (!cond) throw std::runtime_error("EAM cloud optics: " + msg);
  }

  template <typename HView>
  static auto to_device(const HView& h) {
    using DView = Kokkos::View<typename HView::non_const_data_type, LayoutT, DeviceT>;
    DView d(h.label(), h.layout());
    Kokkos::deep_copy(d, h);
    return d;
  }
};

} // namespace rrtmgp
} // namespace scream

#endif
