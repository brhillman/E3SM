#ifndef P3_NR_CONSERVATION_IMPL_HPP
#define P3_NR_CONSERVATION_IMPL_HPP

#include "p3_functions.hpp" // for ETI only but harmless for GPU

namespace scream {
namespace p3 {

/*
 * Implementation of p3 nr_conservation. Clients should NOT
 * #include this file, but include p3_functions.hpp instead.
 */

template<typename S, typename D>
KOKKOS_FUNCTION
void Functions<S,D>::nr_conservation(const Pack& nr, const Pack& ni2nr_melt_tend, const Pack& nr_ice_shed_tend, const Pack& ncshdc, const Pack& nc2nr_autoconv_tend, const Real& dt, const Real& nmltratio, Pack& nr_collect_tend, Pack& nr2ni_immers_freeze_tend, Pack& nr_selfcollect_tend, Pack& nr_evap_tend, const Mask& context, const bool implicit_sinks)
{
  const auto sink_nr = (nr_collect_tend + nr2ni_immers_freeze_tend + nr_selfcollect_tend + nr_evap_tend)*dt;
  const auto source_nr = nr + (ni2nr_melt_tend*nmltratio + nr_ice_shed_tend + ncshdc + nc2nr_autoconv_tend)*dt;
  // implicit_sinks: backward Euler for the sinks, as in rain_water_conservation
  // (scale by source/(nr + sink) where the sinks exceed this step's production).
  // sink_nr can be negative (self-collection breakup); then nothing is limited.
  const auto mask = (implicit_sinks ? (sink_nr > source_nr - nr && sink_nr > 0)
                                    : (sink_nr > source_nr)) && context;
  if (mask.any()) {
    const auto ratio = implicit_sinks ? Pack(source_nr/(nr + sink_nr)) : Pack(source_nr/sink_nr);
    nr_collect_tend.set(mask, nr_collect_tend*ratio);
    nr2ni_immers_freeze_tend.set(mask, nr2ni_immers_freeze_tend*ratio);
    nr_selfcollect_tend.set(mask, nr_selfcollect_tend*ratio);
    nr_evap_tend.set(mask, nr_evap_tend*ratio);
  }
}

} // namespace p3
} // namespace scream

#endif
