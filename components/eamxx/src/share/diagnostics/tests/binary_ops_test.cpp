#include <catch2/catch.hpp>

#include <algorithm>
#include <cmath>

#include "share/diagnostics/register_diagnostics.hpp"
#include "share/physics/physics_constants.hpp"
#include "share/field/field_utils.hpp"
#include "share/grid/point_grid.hpp"
#include "share/core/eamxx_setup_random_test.hpp"
#include "share/util/eamxx_universal_constants.hpp"

namespace scream {


TEST_CASE("binary_ops") {
  using namespace ShortFieldTagsNames;
  using namespace ekat::units;

  // A world comm
  ekat::Comm comm(MPI_COMM_WORLD);

  // A time stamp
  util::TimeStamp t0({2024, 1, 1}, {0, 0, 0});

  // Create a grids manager - single column for these tests
  const int nlevs = 201;
  const int ncols = 260;

  auto grid = create_point_grid("physics",ncols,nlevs,comm);

  // Input (randomized) qc, qv
  FieldLayout scalar2d_layout = grid->get_3d_scalar_layout(LEV);
  FieldIdentifier qc_fid("qc", scalar2d_layout, kg / kg, grid->name());
  FieldIdentifier qv_fid("qv", scalar2d_layout, kg / kg, grid->name());
  FieldIdentifier m_fid("m", scalar2d_layout, kg, grid->name());

  Field qc(qc_fid, true);
  Field qv(qv_fid, true);
  Field m(m_fid, true);

  // Random number generator seed
  int seed = get_random_test_seed();

  // Construct the Diagnostics
  auto &diag_factory = DiagnosticFactory::instance();
  register_diagnostics();

  ekat::ParameterList params_plus, params_times, params_scl_scl;
  REQUIRE_THROWS(diag_factory.create("BinaryOp", comm,
                                     params_plus, grid));  // No 'arg1', 'arg2', or 'binary_op'

  // Set time for qc and randomize its values
  qc.get_header().get_tracking().update_time_stamp(t0);
  qv.get_header().get_tracking().update_time_stamp(t0);
  m.get_header().get_tracking().update_time_stamp(t0);
  randomize_uniform(qc, seed++, 0, 200);
  randomize_uniform(qv, seed++, 0, 200);
  randomize_uniform(m,  seed++, 0, 200);

  // Create random mask fields for qc/qv
  qc.create_valid_mask();
  qv.create_valid_mask();
  randomize_uniform(qc.get_valid_mask(),seed++);
  randomize_uniform(qv.get_valid_mask(),seed++);

  // Create and set up the diagnostic
  params_plus.set("grid_name", grid->name());
  params_plus.set<std::string>("arg1", "qc");
  params_plus.set<std::string>("arg2", "qv");
  params_plus.set<std::string>("binary_op", "starcraft");
  REQUIRE_THROWS(diag_factory.create("BinaryOp", comm, params_plus, grid));  // Unknown binary_op
  params_plus.set<std::string>("binary_op", "plus");
  auto plus_diag = diag_factory.create("BinaryOp", comm, params_plus, grid);

  params_times.set("grid_name", grid->name());
  params_times.set<std::string>("arg1", "m");
  params_times.set<std::string>("arg2", "gravit");
  params_times.set<std::string>("binary_op", "times");
  auto prod_diag = diag_factory.create("BinaryOp", comm, params_times, grid);

  params_scl_scl.set("grid_name", grid->name());
  params_scl_scl.set<std::string>("arg1", "Avogad");
  params_scl_scl.set<std::string>("arg2", "boltz");
  params_scl_scl.set<std::string>("binary_op", "times");
  auto prod_scl_scl = diag_factory.create("BinaryOp", comm, params_scl_scl, grid);

  plus_diag->set_input_field(qc);
  plus_diag->set_input_field(qv);
  plus_diag->initialize();

  prod_diag->set_input_field(m);
  prod_diag->initialize();

  prod_scl_scl->initialize();

  // Run diag
  plus_diag->compute(t0);
  prod_diag->compute(t0);
  prod_scl_scl->compute(t0);

  auto plus_diag_f = plus_diag->get(); plus_diag_f.sync_to_host();
  auto prod_diag_f = prod_diag->get(); prod_diag_f.sync_to_host();
  auto rgas_diag_f = prod_scl_scl->get(); rgas_diag_f.sync_to_host();

  // Check that the output fields have the right values
  const auto g = physics::Constants<Real>::gravit.value;

  // field*constant diag
  m.scale(g);
  REQUIRE (not prod_diag_f.has_valid_mask());
  REQUIRE (views_are_equal(prod_diag_f,m));

  // field+field diag
  REQUIRE (plus_diag_f.has_valid_mask());
  auto tgt_mask = qc.get_valid_mask().clone(CloneFlags::CopyData);
  tgt_mask.scale(qv.get_valid_mask());
  REQUIRE (views_are_equal(tgt_mask,plus_diag_f.get_valid_mask()));

  qv.update(qc,1,1);
  auto tol = std::numeric_limits<Real>::epsilon()*1e2*0;
  REQUIRE (views_are_equal(plus_diag_f,qv,tol));

  // constant*constant diag
  REQUIRE (rgas_diag_f.get_view<Real,Host>()()==physics::Constants<Real>::dictionary().at("Rgas").value);

  // Two fields on different grids are an error
  Field qv_other(FieldIdentifier("qv", scalar2d_layout, kg / kg, "other_grid"), true);
  auto plus_other = diag_factory.create("BinaryOp", comm, params_plus, grid);
  plus_other->set_input_field(qc);
  plus_other->set_input_field(qv_other);
  REQUIRE_THROWS(plus_other->initialize());
}

TEST_CASE("binary_op_constants_do_not_shadow_fields")
{
  // No constant has the name of a field: omega is the vertical velocity
  const auto& dict = physics::Constants<Real>::dictionary();
  REQUIRE (dict.find("omega")==dict.end());
  REQUIRE (dict.find("omega_earth")!=dict.end());

  ekat::Comm comm(MPI_COMM_WORLD);
  auto grid = create_point_grid("physics",16,8,comm);
  auto &diag_factory = DiagnosticFactory::instance();
  register_diagnostics();

  ekat::ParameterList p;
  p.set("grid_name", grid->name());
  p.set<std::string>("arg1","omega");
  p.set<std::string>("arg2","qv");
  p.set<std::string>("binary_op","times");
  auto diag = diag_factory.create("BinaryOp",comm,p,grid);
  const auto& inputs = diag->get_input_fields_names();
  REQUIRE (std::find(inputs.begin(),inputs.end(),"omega")!=inputs.end());
  REQUIRE (std::find(inputs.begin(),inputs.end(),"qv")!=inputs.end());
}

TEST_CASE("binary_op_pow")
{
  // Exponentiation, e.g. 10**(dBZ/10) to get linear reflectivity, so that it
  // can be remapped (averaged) in linear units and converted back offline.
  using namespace ShortFieldTagsNames;
  using namespace ekat::units;

  ekat::Comm comm(MPI_COMM_WORLD);
  util::TimeStamp t0({2024, 1, 1}, {0, 0, 0});
  const int ncols = 16, nlevs = 8;
  auto grid = create_point_grid("physics",ncols,nlevs,comm);
  auto &diag_factory = DiagnosticFactory::instance();
  register_diagnostics();

  const auto lay = grid->get_3d_scalar_layout(LEV);
  Field z (FieldIdentifier("dbz", lay, none, grid->name()), true);
  Field e (FieldIdentifier("e",   lay, none, grid->name()), true);
  Field T (FieldIdentifier("T_mid", lay, K,  grid->name()), true);
  for (auto f : {&z,&e,&T}) f->get_header().get_tracking().update_time_stamp(t0);
  int seed = get_random_test_seed();
  randomize_uniform(z, seed++, -40, 70);
  randomize_uniform(e, seed++, 0.5, 2);
  randomize_uniform(T, seed++, 200, 300);

  auto make = [&](const std::string& a1, const std::string& a2, const std::vector<Field>& ins) {
    ekat::ParameterList p;
    p.set("grid_name", grid->name());
    p.set<std::string>("arg1",a1);
    p.set<std::string>("arg2",a2);
    p.set<std::string>("binary_op","pow");
    auto d = diag_factory.create("BinaryOp",comm,p,grid);
    for (const auto& f : ins) d->set_input_field(f);
    d->initialize();
    d->compute(t0);
    return d;
  };

  // Host reference: expected(i,k) = f(i,k), compared with a relative tolerance
  auto check = [&](const Field& d, auto&& f) {
    d.sync_to_host();
    auto v = d.get_view<const Real**,Host>();
    for (int i=0; i<ncols; ++i) {
      for (int k=0; k<nlevs; ++k) {
        REQUIRE (v(i,k) == Approx(f(i,k)).epsilon(1e-5));
      }
    }
  };
  z.sync_to_host(); e.sync_to_host();
  auto zh = z.get_view<const Real**,Host>();
  auto eh = e.get_view<const Real**,Host>();

  // scalar ** field: dBZ -> linear Ze (the field here is dbz/10, as a request would build it)
  // clone allocates; it does not copy data by default
  Field z10 = z.clone("dbz_over_10");
  z10.deep_copy(z);
  z10.scale(Real(0.1));
  z10.get_header().get_tracking().update_time_stamp(t0);
  auto d1 = make("10",z10.name(),{z10});
  REQUIRE (d1->get().get_header().get_identifier().get_units()==none);
  check(d1->get(),[&](int i,int k){ return std::pow(Real(10),zh(i,k)/10); });

  // field ** scalar, and field ** field
  auto d2 = make("e","3",{e});
  check(d2->get(),[&](int i,int k){ return std::pow(eh(i,k),Real(3)); });
  auto d3 = make("e","e",{e});
  check(d3->get(),[&](int i,int k){ return std::pow(eh(i,k),eh(i,k)); });

  // scalar ** scalar is a constant
  auto d4 = make("2","10",{});
  d4->get().sync_to_host();
  REQUIRE (d4->get().get_view<const Real,Host>()() == Approx(1024));

  // Masked input: entries outside the mask are left alone (not raised to a power)
  Field zm = z10.clone("dbz_masked");
  zm.deep_copy(z10);
  zm.get_header().get_tracking().update_time_stamp(t0);
  zm.sync_to_host();
  auto& m = zm.create_valid_mask();
  m.deep_copy(1);
  m.sync_to_host();
  {
    auto mh = m.get_view<int**,Host>();
    auto vh = zm.get_view<Real**,Host>();
    mh(0,0) = 0;
    vh(0,0) = 1e20;   // a fill value: 10**1e20 would overflow
    m.sync_to_dev();
    zm.sync_to_dev();
  }
  auto d5 = make("10",zm.name(),{zm});
  REQUIRE (d5->get().has_valid_mask());
  d5->get().sync_to_host();
  d5->get().get_valid_mask().sync_to_host();
  auto v5 = d5->get().get_view<const Real**,Host>();
  REQUIRE (d5->get().get_valid_mask().get_view<const int**,Host>()(0,0)==0);
  REQUIRE (std::isfinite(v5(0,0)));
  REQUIRE (v5(1,0) == Approx(std::pow(Real(10),zh(1,0)/10)).epsilon(1e-5));

  // Masked field ** field: same rule, masked entries are not touched
  Field em = e.clone("e_masked");
  em.deep_copy(e);
  em.get_header().get_tracking().update_time_stamp(t0);
  em.sync_to_host();
  auto& me = em.create_valid_mask();
  me.deep_copy(1);
  me.sync_to_host();
  {
    auto mh = me.get_view<int**,Host>();
    auto vh = em.get_view<Real**,Host>();
    mh(0,1) = 0;
    vh(0,1) = 1e20;
    me.sync_to_dev();
    em.sync_to_dev();
  }
  auto d6 = make(em.name(),"e",{em,e});
  d6->get().sync_to_host();
  auto v6 = d6->get().get_view<const Real**,Host>();
  REQUIRE (std::isfinite(v6(0,1)));
  REQUIRE (v6(2,3) == Approx(std::pow(eh(2,3),eh(2,3))).epsilon(1e-5));

  // Dimensioned operands are rejected
  REQUIRE_THROWS_WITH (make("T_mid","2",{T}), Catch::Contains("dimensionless"));
  REQUIRE_THROWS_WITH (make("2","T_mid",{T}), Catch::Contains("dimensionless"));
}


}  // namespace scream
