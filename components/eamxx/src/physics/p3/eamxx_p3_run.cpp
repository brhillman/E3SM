#include "physics/p3/eamxx_p3_process_interface.hpp"
#include "share/util/eamxx_timing.hpp"

#include <ekat_team_policy_utils.hpp>

namespace scream {

void P3Microphysics::run_impl (const double dt)
{
  using TPF = ekat::TeamPolicyFactory<KT::ExeSpace>;

  // Set the dt for p3 postprocessing
  p3_postproc.m_dt = dt;

  // Create policy for pre and post process pfor
  const auto nlev_packs  = ekat::npack<Pack>(m_num_levs);
  const auto policy = TPF::get_default_team_policy(m_num_cols, nlev_packs);

  // Assign values to local arrays used by P3, these are now stored in p3_loc.
  start_timer("EAMxx::P3::pre_process");
  Kokkos::parallel_for(
    "p3_pre_process",
    policy,
    p3_preproc
  );
  Kokkos::fence();
  stop_timer("EAMxx::P3::pre_process");

  // Update the variables in the p3 input structures with local values.

  infrastructure.dt = dt;
  infrastructure.it++;

  // Reset internal WSM variables.
  workspace_mgr.reset_internals();

  // Run p3 main
  get_field_out("micro_liq_ice_exchange").deep_copy(0.0);
  get_field_out("micro_vap_liq_exchange").deep_copy(0.0);
  get_field_out("micro_vap_ice_exchange").deep_copy(0.0);

  // Optional extra p3 diags
  if (runtime_options.extra_p3_diags) {
    get_field_out("qr2qv_evap").deep_copy(0.0);
    get_field_out("qi2qv_sublim").deep_copy(0.0);
    get_field_out("qc2qr_accret").deep_copy(0.0);
    get_field_out("qc2qr_autoconv").deep_copy(0.0);
    get_field_out("qv2qi_vapdep").deep_copy(0.0);
    get_field_out("qc2qi_berg").deep_copy(0.0);
    get_field_out("qc2qr_ice_shed").deep_copy(0.0);
    get_field_out("qc2qi_collect").deep_copy(0.0);
    get_field_out("qr2qi_collect").deep_copy(0.0);
    get_field_out("qc2qi_hetero_freeze").deep_copy(0.0);
    get_field_out("qr2qi_immers_freeze").deep_copy(0.0);
    get_field_out("qi2qr_melt").deep_copy(0.0);
    get_field_out("qr_sed").deep_copy(0.0);
    get_field_out("qc_sed").deep_copy(0.0);
    get_field_out("qi_sed").deep_copy(0.0);
    get_field_out("ni_nucleat").deep_copy(0.0);
    get_field_out("ni_hetfrz_cnt").deep_copy(0.0);
    get_field_out("nc2ni_immers_freeze").deep_copy(0.0);
    get_field_out("nr2ni_immers_freeze").deep_copy(0.0);
    get_field_out("ni_selfcollect").deep_copy(0.0);
    get_field_out("ni_sublim").deep_copy(0.0);
    get_field_out("ni2nr_melt").deep_copy(0.0);
    get_field_out("ni_sed").deep_copy(0.0);
    get_field_out("ni_homog_freeze").deep_copy(0.0);
    get_field_out("ni_limiter").deep_copy(0.0);
  }

  // Ice-origin tags need ni (now dry) at the start of p3_main
  if (runtime_options.do_ice_origin_tags) {
    const auto ni = get_field_out("ni").get_view<const Real**>();
    const auto ni_start = m_ni_start;
    const int nlev = m_num_levs;
    Kokkos::parallel_for("p3_ni_start",
      Kokkos::MDRangePolicy<KT::ExeSpace, Kokkos::Rank<2>>({0, 0}, {m_num_cols, nlev}),
      KOKKOS_LAMBDA (const int i, const int k) { ni_start(i,k) = ni(i,k); });
  }

  start_timer("EAMxx::P3::p3_main");
  P3F::p3_main(runtime_options, prog_state, diag_inputs, diag_outputs, infrastructure,
               history_only, lookup_tables,
#ifdef SCREAM_P3_SMALL_KERNELS
               temporaries,
#endif
               workspace_mgr, m_num_cols, m_num_levs);
  stop_timer("EAMxx::P3::p3_main");

  if (runtime_options.do_ice_origin_tags) {
    start_timer("EAMxx::P3::ice_origin_tags");
    update_ice_origin_tags(dt);
    stop_timer("EAMxx::P3::ice_origin_tags");
  }

  // Conduct the post-processing of the p3_main output.
  start_timer("EAMxx::P3::post_process");
  Kokkos::parallel_for(
    "p3_post_process",
    policy,
    p3_postproc
  );
  Kokkos::fence();
  stop_timer("EAMxx::P3::post_process");
}

// Ice-origin tags. Each level's ice number is split into four parts:
// deposition nucleation (nuc), immersion and CNT freezing (imm), homogeneous
// freezing of cloud and rain (hom), and the untagged rest (ice present when
// tagging started, or added by P3's limiters). Three are advected tracers;
// untagged = ni - nuc - imm - hom. After p3_main, the parts are stepped
// through P3's sequence using the extra_p3_diags ni terms:
//   1. part 2 processes: sources add to their tag; aggregation, sublimation
//      and melting remove number from all parts in proportion;
//   2. sedimentation: the ni flux through each level interface is rebuilt
//      from ni_sed (top down; nothing enters the top level) and carries the
//      composition of the level it leaves, after mixing in what fell into
//      it. This is first order: P3 sub-steps sedimentation, so ice can cross
//      more than one level in a step;
//   3. homogeneous freezing adds to hom;
//   4. limiters (max_total_ni, size limits, clipping) and any residual: all
//      parts are scaled to P3's final ni (if nothing is tagged, the final ni
//      is untagged).
// Works on dry mixing ratios, like p3_main; the tags are converted with the
// same factors the pre/post-processing applies to ni.
void P3Microphysics::update_ice_origin_tags (const double dt)
{
  const int nlev = m_num_levs;
  const auto ni       = get_field_out("ni").get_view<const Real**>();  // dry here
  const auto ni_start = m_ni_start;
  const auto dp       = get_field_in("pseudo_density").get_view<const Real**>();
  const auto dp_dry   = get_field_in("pseudo_density_dry").get_view<const Real**>();
  const auto t_nuc    = get_field_out("ni_nuc_tag").get_view<Real**>();
  const auto t_imm    = get_field_out("ni_imm_tag").get_view<Real**>();
  const auto t_hom    = get_field_out("ni_hom_tag").get_view<Real**>();
  const auto nucleat  = get_field_out("ni_nucleat").get_view<const Real**>();
  const auto cnt      = get_field_out("ni_hetfrz_cnt").get_view<const Real**>();
  const auto nc2ni    = get_field_out("nc2ni_immers_freeze").get_view<const Real**>();
  const auto nr2ni    = get_field_out("nr2ni_immers_freeze").get_view<const Real**>();
  const auto selfcoll = get_field_out("ni_selfcollect").get_view<const Real**>();
  const auto sublim   = get_field_out("ni_sublim").get_view<const Real**>();
  const auto melt     = get_field_out("ni2nr_melt").get_view<const Real**>();
  const auto sed      = get_field_out("ni_sed").get_view<const Real**>();
  const auto homog    = get_field_out("ni_homog_freeze").get_view<const Real**>();
  const Real dtr = dt;

  // One thread per column: the sedimentation flux runs top down.
  Kokkos::parallel_for("p3_ice_origin_tags",
    Kokkos::RangePolicy<KT::ExeSpace>(0, m_num_cols),
    KOKKOS_LAMBDA (const int i) {
      constexpr int NP = 4;            // nuc, imm, hom, untagged
      Real f_in[NP] = {0, 0, 0, 0};    // composition of the flux into this level
      Real F_in = 0;                   // number flux into this level (ni x dp_dry per step)
      for (int k = 0; k < nlev; ++k) {
        const Real to_dry = dp(i,k) / dp_dry(i,k);
        const Real n0 = Kokkos::max(ni_start(i,k), Real(0));
        Real c[NP] = {Kokkos::max(t_nuc(i,k), Real(0)) * to_dry,
                      Kokkos::max(t_imm(i,k), Real(0)) * to_dry,
                      Kokkos::max(t_hom(i,k), Real(0)) * to_dry, 0};
        Real tagged = c[0] + c[1] + c[2];
        if (tagged > n0) {  // advection/mixing can push the tags past ni
          const Real r = n0 > 0 ? n0 / tagged : Real(0);
          c[0] *= r; c[1] *= r; c[2] *= r;
          tagged = c[0] + c[1] + c[2];
        }
        c[3] = n0 - tagged;

        // 1. Part 2 processes
        c[0] += dtr * nucleat(i,k);
        c[1] += dtr * (cnt(i,k) + nc2ni(i,k) + nr2ni(i,k));
        Real tot = c[0] + c[1] + c[2] + c[3];
        if (tot > 0) {
          const Real loss = dtr * (selfcoll(i,k) + sublim(i,k) + melt(i,k));
          const Real r = Kokkos::max(tot - loss, Real(0)) / tot;
          for (int j = 0; j < NP; ++j) c[j] *= r;
        }

        // 2. Sedimentation
        const Real m = dp_dry(i,k);
        Real pool = 0;
        for (int j = 0; j < NP; ++j) {
          c[j] += F_in * f_in[j] / m;
          pool += c[j];
        }
        const Real F_out = Kokkos::max(F_in - dtr * sed(i,k) * m, Real(0));
        const Real r = pool > 0 ? Kokkos::max(pool - F_out / m, Real(0)) / pool : Real(0);
        for (int j = 0; j < NP; ++j) {
          f_in[j] = pool > 0 ? c[j] / pool : Real(0);  // composition leaving this level
          c[j] *= r;
        }
        F_in = F_out;

        // 3. Homogeneous freezing
        c[2] += dtr * homog(i,k);

        // 4. Limiters and residual: match P3's final ni
        const Real n1 = Kokkos::max(ni(i,k), Real(0));
        tot = c[0] + c[1] + c[2] + c[3];
        const Real s = tot > 0 ? n1 / tot : Real(0);
        t_nuc(i,k) = c[0] * s / to_dry;
        t_imm(i,k) = c[1] * s / to_dry;
        t_hom(i,k) = c[2] * s / to_dry;
      }
    });
  Kokkos::fence();
}

} // namespace scream
