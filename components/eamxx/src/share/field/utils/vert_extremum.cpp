#include "share/field/field_utils.hpp"
#include "share/field/field.hpp"
#include "share/util/eamxx_universal_constants.hpp"

#include <ekat_team_policy_utils.hpp>

#include <type_traits>

namespace scream {

namespace impl {

// Keep the larger (max) or smaller (min) of acc and v
template <typename ST, bool IsMax>
KOKKOS_INLINE_FUNCTION
void keep_extremum (ST& acc, const ST v)
{
  if (IsMax ? (v > acc) : (v < acc)) acc = v;
}

// Max or min of f_in along its last dimension, skipping entries whose valid
// mask is 0. Where no level is valid, f_out is set to the fill value, and, if
// f_out has a valid mask, the mask records where any level was valid.
template <typename ST, bool IsMax>
void vert_extremum_impl (const Field &f_out, const Field &f_in)
{
  using TeamPolicy = Kokkos::TeamPolicy<Field::device_t::execution_space>;
  using TeamMember = typename TeamPolicy::member_type;
  using TPF        = ekat::TeamPolicyFactory<DefaultDevice::execution_space>;
  using Reducer    = std::conditional_t<IsMax,Kokkos::Max<ST>,Kokkos::Min<ST>>;

  const auto& l_in = f_in.get_header().get_identifier().get_layout();

  const bool in_masked  = f_in.has_valid_mask();
  const bool out_masked = f_out.has_valid_mask();

  const int nlevs = l_in.dim(l_in.rank() - 1);
  constexpr ST fill = constants::fill_value<ST>;

  switch(l_in.rank()) {
    case 1: {
      using mask_in_t  = Field::view_dev_t<const int*>;
      using mask_out_t = Field::view_dev_t<int>;

      auto mask   = in_masked  ? f_in.get_valid_mask().get_view<const int*>() : mask_in_t{};
      auto mask_o = out_masked ? f_out.get_valid_mask().get_view<int>() : mask_out_t{};
      auto v_in   = f_in.get_view<const ST*>();
      auto v_out  = f_out.get_view<ST>();

      auto policy = Kokkos::RangePolicy<Field::device_t::execution_space>(0,nlevs);
      ST ext;
      auto ext_reduce = KOKKOS_LAMBDA(const int k, ST& acc) {
        if (not in_masked or mask(k)) keep_extremum<ST,IsMax>(acc, v_in(k));
      };
      Kokkos::parallel_reduce(f_out.name(), policy, ext_reduce, Reducer(ext));

      int nvalid = nlevs;
      if (in_masked) {
        auto count = KOKKOS_LAMBDA(const int k, int& acc) { acc += mask(k) ? 1 : 0; };
        Kokkos::parallel_reduce(f_out.name()+"_count", policy, count, Kokkos::Sum<int>(nvalid));
      }
      Kokkos::deep_copy(v_out, nvalid>0 ? ext : fill);
      if (out_masked) {
        Kokkos::deep_copy(mask_o, nvalid>0 ? 1 : 0);
      }
    } break;
    case 2: {
      using mask_in_t  = Field::view_dev_t<const int**>;
      using mask_out_t = Field::view_dev_t<int*>;

      auto mask   = in_masked  ? f_in.get_valid_mask().get_view<const int**>() : mask_in_t{};
      auto mask_o = out_masked ? f_out.get_valid_mask().get_view<int*>() : mask_out_t{};
      auto v_in   = f_in.get_view<const ST**>();
      auto v_out  = f_out.get_view<ST*>();
      const int d0 = l_in.dim(0);

      auto policy = TPF::get_default_team_policy(d0, nlevs);
      auto outer  = KOKKOS_LAMBDA(const TeamMember& tm) {
        const int i = tm.league_rank();
        auto tvr = Kokkos::TeamVectorRange(tm, nlevs);

        ST ext;
        auto inner = [&](const int k, ST& acc) {
          if (not in_masked or mask(i,k)) keep_extremum<ST,IsMax>(acc, v_in(i,k));
        };
        Kokkos::parallel_reduce(tvr, inner, Reducer(ext));

        int nvalid = nlevs;
        if (in_masked) {
          auto count = [&](const int k, int& acc) { acc += mask(i,k) ? 1 : 0; };
          Kokkos::parallel_reduce(tvr, count, Kokkos::Sum<int>(nvalid));
        }
        Kokkos::single(Kokkos::PerTeam(tm),[&]() {
          v_out(i) = nvalid>0 ? ext : fill;
          if (out_masked) mask_o(i) = nvalid>0 ? 1 : 0;
        });
      };
      Kokkos::parallel_for(f_out.name(), policy, outer);
    } break;
    case 3: {
      using mask_in_t  = Field::view_dev_t<const int***>;
      using mask_out_t = Field::view_dev_t<int**>;

      auto mask   = in_masked  ? f_in.get_valid_mask().get_view<const int***>() : mask_in_t{};
      auto mask_o = out_masked ? f_out.get_valid_mask().get_view<int**>() : mask_out_t{};
      auto v_in   = f_in.get_view<const ST***>();
      auto v_out  = f_out.get_view<ST**>();
      const int d0 = l_in.dim(0);
      const int d1 = l_in.dim(1);

      auto policy = TPF::get_default_team_policy(d0*d1, nlevs);
      auto outer  = KOKKOS_LAMBDA(const TeamMember& tm) {
        const int idx = tm.league_rank();
        const int i   = idx / d1;
        const int j   = idx % d1;
        auto tvr = Kokkos::TeamVectorRange(tm, nlevs);

        ST ext;
        auto inner = [&](const int k, ST& acc) {
          if (not in_masked or mask(i,j,k)) keep_extremum<ST,IsMax>(acc, v_in(i,j,k));
        };
        Kokkos::parallel_reduce(tvr, inner, Reducer(ext));

        int nvalid = nlevs;
        if (in_masked) {
          auto count = [&](const int k, int& acc) { acc += mask(i,j,k) ? 1 : 0; };
          Kokkos::parallel_reduce(tvr, count, Kokkos::Sum<int>(nvalid));
        }
        Kokkos::single(Kokkos::PerTeam(tm),[&]() {
          v_out(i,j) = nvalid>0 ? ext : fill;
          if (out_masked) mask_o(i,j) = nvalid>0 ? 1 : 0;
        });
      };
      Kokkos::parallel_for(f_out.name(), policy, outer);
    } break;
    default:
      EKAT_ERROR_MSG("Error! Unsupported field rank in vert_max/vert_min.\n");
  }
}

template <bool IsMax>
void vert_extremum (const Field& f_out, const Field& f_in)
{
  using namespace ShortFieldTagsNames;

  const std::string fname = IsMax ? "[vert_max]" : "[vert_min]";

  EKAT_REQUIRE_MSG (f_out.is_allocated() and f_in.is_allocated(),
    fname + " Error! Output and/or input field was not yet allocated.\n");

  const auto& l_out = f_out.get_header().get_identifier().get_layout();
  const auto& l_in  = f_in.get_header().get_identifier().get_layout();

  EKAT_REQUIRE_MSG (l_in.rank() >= 1 and l_in.rank() <= 3,
    fname + " Error! The input field must be rank-1, rank-2, or rank-3.\n"
    " - input field layout: " + l_in.to_string() + "\n");
  EKAT_REQUIRE_MSG (l_in.tags().back() == LEV or l_in.tags().back() == ILEV,
    fname + " Error! The input field layout must have LEV (or ILEV) as its last dimension.\n"
    " - input field layout: " + l_in.to_string() + "\n");
  EKAT_REQUIRE_MSG (l_in.dims().back() > 0,
    fname + " Error! The input field must have a non-zero level dimension.\n"
    " - input field layout: " + l_in.to_string() + "\n");
  EKAT_REQUIRE_MSG (l_out == l_in.clone().strip_dim(l_in.rank() - 1),
    fname + " Error! The output field layout must match the input field layout (without level tag).\n"
    " - input field layout : " + l_in.to_string() + "\n"
    " - output field layout: " + l_out.to_string() + "\n");

  const auto dt = f_in.data_type();
  EKAT_REQUIRE_MSG (f_out.data_type()==dt,
    fname + " Error! The input and output fields must have the same data type.\n"
    " - input field data type : " + e2str(dt) + "\n"
    " - output field data type: " + e2str(f_out.data_type()) + "\n");

  switch(dt) {
    case DataType::IntType:
      vert_extremum_impl<int,IsMax>(f_out,f_in);
      break;
    case DataType::FloatType:
      vert_extremum_impl<float,IsMax>(f_out,f_in);
      break;
    case DataType::DoubleType:
      vert_extremum_impl<double,IsMax>(f_out,f_in);
      break;
    default:
      EKAT_ERROR_MSG (fname + " Error! Unsupported data type.\n");
  }
}

} // namespace impl

void vert_max (const Field& f_out, const Field& f_in)
{
  impl::vert_extremum<true>(f_out,f_in);
}

void vert_min (const Field& f_out, const Field& f_in)
{
  impl::vert_extremum<false>(f_out,f_in);
}

} // namespace scream
