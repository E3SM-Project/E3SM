#include <catch2/catch.hpp>

#include "share/physics/physics_constants.hpp"
#include "share/diagnostics/register_diagnostics.hpp"
#include "share/field/field_utils.hpp"
#include "share/grid/point_grid.hpp"
#include "share/core/eamxx_setup_random_test.hpp"
#include "share/util/eamxx_universal_constants.hpp"

#include <ekat_fpe.hpp>

#include <cfenv>
#include <limits>
#include <vector>
#include <cmath>
#include <string>

namespace scream {

namespace {

using namespace ShortFieldTagsNames;

ekat::ParameterList make_params (const std::string& grid_name,
                                 const std::string& base,
                                 const std::string& exponent)
{
  ekat::ParameterList params;
  params.set<std::string>("grid_name",grid_name);
  params.set<std::string>("base",base);
  params.set<std::string>("exponent",exponent);
  return params;
}

std::shared_ptr<AbstractDiagnostic>
make_diag (const ekat::ParameterList& params, const Field& f,
           const std::shared_ptr<const AbstractGrid>& grid)
{
  auto diag = DiagnosticFactory::instance().create("FieldPow",grid->get_comm(),params,grid);
  diag->set_input_field(f);
  diag->initialize();
  return diag;
}

// The fields in these tests are not padded, so their data is contiguous
const Real* host_data (const Field& f) {
  return f.get_internal_view_data<const Real,Host>();
}
const int* host_mask (const Field& f) {
  return f.get_internal_view_data<const int,Host>();
}

// Whether x^p is defined (the exponent is never 0). Whether p is an integer is passed in,
// since it is a property of the exponent as written, not of its (maybe rounded) value
bool in_domain (const Real x, const double p, const bool p_is_int) {
  return x>0 or (x==0 and p>0) or (x<0 and p_is_int);
}

} // anonymous namespace

TEST_CASE("field_pow") {
  using namespace ekat::units;

  ekat::Comm comm(MPI_COMM_WORLD);
  util::TimeStamp t0({2024, 1, 1}, {0, 0, 0});

  const int nlevs = 17;
  const int ncols = 13;
  const int ncmps = 3;
  auto grid = create_point_grid("physics",ncols,nlevs,comm);
  const auto gn = grid->name();

  register_diagnostics();
  auto& factory = DiagnosticFactory::instance();

  int seed = get_random_test_seed(&comm);

  // A dimensionless field and a field with units, so that the units checks can be exercised
  const auto scalar3d = grid->get_3d_scalar_layout(LEV);
  Field q (FieldIdentifier("q", scalar3d, kg/kg, gn), true);
  Field pm(FieldIdentifier("pm",scalar3d, Pa,    gn), true);
  q.get_header().get_tracking().update_time_stamp(t0);
  pm.get_header().get_tracking().update_time_stamp(t0);
  randomize_uniform(q, seed++,-2,2);
  randomize_uniform(pm,seed++, 1,2);

  SECTION ("params") {
    // A literal out of range makes some from_chars raise FE_OVERFLOW (and FE_UNDERFLOW),
    // which is a SIGFPE where FPEs are trapped (fpe builds): only test it where it is not
    const bool trap_range = (ekat::get_enabled_fpes() & (FE_OVERFLOW | FE_UNDERFLOW))!=0;

    ekat::ParameterList params;
    params.set<std::string>("grid_name",gn);
    REQUIRE_THROWS (factory.create("FieldPow",comm,params,grid)); // No base
    params.set<std::string>("base","q");
    REQUIRE_THROWS (factory.create("FieldPow",comm,params,grid)); // No exponent

    // Numbers and fractions are fine...
    for (std::string good : {"2", "-1", "0.5", "-1.5", "1e-3", "1e20", "1/3", "-2/3", "7/2", "4/2", "2147483647/1", "-2147483647/2147483647"}) {
      REQUIRE_NOTHROW (make_diag(make_params(gn,"q",good),q,grid));
    }
    // ...and anything else is not. Note that 0 is not a valid exponent: 0^0 is not defined.
    std::vector<std::string> bad_exps = {"", "two", "2x", "nan", "inf", "0", "0.0",
                            "2 ", "+1/2", "1/ 2", "1 /2",   // no whitespace, no '+' in a fraction
                            "0/3", "1/0", "1/", "/2", "1/2/3", "0.5/2", "1.5/2",
                            "1/-2",   // the sign goes on the numerator
                            // Out of range: strtoll would saturate these, which would be a different exponent
                            "18446744073709551614/9223372036854775807", "9223372036854775808/1", "1/99999999999999999999",
                            // In range for a long long, but not for an int
                            "2147483648/1", "1/2147483648", "-2147483648/1"};
    if (not trap_range) {
      bad_exps.push_back("1e-400");
      bad_exps.push_back("1e400");
    }
    for (const auto& bad : bad_exps) {
      REQUIRE_THROWS (make_diag(make_params(gn,"q",bad),q,grid));
    }
    // What is made of numbers is known not to be a constant's name: it fails right away, rather
    // than being taken for a field (which would be a missing input)
    std::vector<std::string> numeric_exps = {"nan", "inf", "1/0", "1/-2", "0.5/2", "2147483648/1"};
    if (not trap_range) {
      numeric_exps.push_back("1e400");
    }
    for (const auto& bad : numeric_exps) {
      REQUIRE_THROWS (factory.create("FieldPow",comm,make_params(gn,"q",bad),grid));
    }

    auto p_inv = make_params(gn,"q","2");
    p_inv.set<std::string>("invalid","zero");
    REQUIRE_THROWS (factory.create("FieldPow",comm,p_inv,grid));
    for (std::string ok : {"nan","mask"}) {
      auto p = make_params(gn,"q","2");
      p.set<std::string>("invalid",ok);
      REQUIRE_NOTHROW (factory.create("FieldPow",comm,p,grid));
    }
  }

  SECTION ("units") {
    auto units_of = [&](const std::string& expo) {
      return make_diag(make_params(gn,"pm",expo),pm,grid)->get().get_header().get_identifier().get_units();
    };
    // An integer, however it is written
    REQUIRE (units_of("2")==Pa*Pa);
    REQUIRE (units_of("3")==Pa*Pa*Pa);
    REQUIRE (units_of("-1")==1/Pa);
    REQUIRE (units_of("2.0")==Pa*Pa);
    REQUIRE (units_of("1e2")==pow(Pa,ekat::RationalConstant(100)));
    // A fraction is exact, and so are its equivalents
    REQUIRE (units_of("1/2")==sqrt(Pa));
    REQUIRE (units_of("1/3")==pow(Pa,ekat::RationalConstant(1,3)));
    REQUIRE (units_of("2/6")==pow(Pa,ekat::RationalConstant(1,3)));
    REQUIRE (units_of("-5/17")==pow(Pa,ekat::RationalConstant(-5,17)));
    REQUIRE (units_of("143/500")==pow(Pa,ekat::RationalConstant(143,500)));
    // A decimal that is not an integer is not guessed to be a fraction: write it as one
    for (std::string bad : {"0.5","-1.5","0.2857","1e-3","1e20"}) {
      REQUIRE_THROWS (units_of(bad));
    }
    // The exponent is a Real: in single precision, 2.0000001 is 2
    if (sizeof(Real)>4) {
      REQUIRE_THROWS (units_of("2.0000001"));
    } else {
      REQUIRE (units_of("2.0000001")==pow(Pa,ekat::RationalConstant(2)));
    }

    // A dimensionless, unscaled input stays so, for any exponent, however it is written
    for (std::string expo : {"2","0.2857","1/3","1e-3","1e20"}) {
      auto p = make_params(gn,"q",expo);
      REQUIRE (make_diag(p,q,grid)->get().get_header().get_identifier().get_units()==none);
    }

    // A scaled one does not: g/kg has a scale to raise to the power
    Field qg (FieldIdentifier("qg",scalar3d, g/kg, gn), true);
    qg.get_header().get_tracking().update_time_stamp(t0);
    randomize_uniform(qg,seed++,1,2);
    REQUIRE_NOTHROW (make_diag(make_params(gn,"qg","2"),qg,grid));
    REQUIRE_THROWS (make_diag(make_params(gn,"qg","0.5"),qg,grid));
    REQUIRE_NOTHROW (make_diag(make_params(gn,"qg","1/2"),qg,grid));
  }

  SECTION ("values") {
    // A rank-2 and a rank-3 layout, so that field_pfor is exercised on different ranks
    const auto vector3d = grid->get_3d_vector_layout(LEV,ncmps,"cmp");
    Field v(FieldIdentifier("v",vector3d,kg/kg,gn), true);
    v.get_header().get_tracking().update_time_stamp(t0);
    randomize_uniform(v,seed++,-2,2);

    // Some exact zeros, to hit the edges of the domains
    for (auto f : {q,v}) {
      auto data = f.get_internal_view_data<Real,Host>();
      const auto n = f.get_header().get_identifier().get_layout().size();
      for (int i=0; i<n; i+=7) {
        data[i] = 0;
      }
      f.sync_to_dev();
    }

    // With FPEs trapped (fpe builds), invalid entries can only be tested with invalid='mask'
    const auto fpes = ekat::get_enabled_fpes();
    const bool trap = (fpes & (FE_INVALID | FE_DIVBYZERO))!=0;

    constexpr auto fv = constants::fill_value<Real>;

    // Integer exponents and others. The last one is not an integer, but rounds to 2 in a float:
    // there, it is one (the exponent is a Real), and then what a negative x^p gives with
    // invalid='nan' depends on the precision.
    struct Expo {
      std::string s;
      double      p;
      bool        nan_is_not_finite;
    };
    const std::vector<Expo> expos = {
      {"2",2,true}, {"3",3,true}, {"-1",-1,true}, {"-2",-2,true},
      {"4",4,true}, {"0.5",0.5,true}, {"1.5",1.5,true}, {"-1.5",-1.5,true},
      {"1/3",1.0/3,true}, {"-2/3",-2.0/3,true}, {"1",1,true},
      {"4/2",2,true}, {"33554433/16777216",2.0+1.0/16777216,false},
    };
    for (const auto& e : expos) {
      const Real p = static_cast<Real>(e.p);
      const bool is_int = p==std::round(p);
      for (auto x : {q,v}) {
        const auto n = x.get_header().get_identifier().get_layout().size();
        const auto x_h = host_data(x);

        for (std::string invalid : {"nan","mask"}) {
          if (invalid=="nan" and trap) {
            bool any_invalid = false;
            for (int i=0; i<n; ++i) {
              any_invalid |= not in_domain(x_h[i],e.p,is_int);
            }
            if (any_invalid) {
              continue;
            }
          }
          auto params = make_params(gn,x.name(),e.s);
          params.set<std::string>("invalid",invalid);

          auto diag = make_diag(params,x,grid);
          diag->compute(t0);
          auto d = diag->get();
          d.sync_to_host();
          const auto d_h = host_data(d);

          const bool masked = invalid=="mask";
          REQUIRE (d.has_valid_mask()==masked);
          const int* m_h = nullptr;
          if (masked) {
            d.get_valid_mask().sync_to_host();
            m_h = host_mask(d.get_valid_mask());
          }

          for (int i=0; i<n; ++i) {
            const bool valid = in_domain(x_h[i],e.p,is_int);
            if (masked) {
              REQUIRE (m_h[i]==(valid ? 1 : 0));
            }
            if (valid) {
              REQUIRE (d_h[i]==Approx(std::pow(x_h[i],p)));
            } else if (masked) {
              REQUIRE (d_h[i]==fv);
            } else if (e.nan_is_not_finite) {
              // Whatever the math library gives, NaN or inf
              REQUIRE (not std::isfinite(d_h[i]));
            }
          }
        }
      }
    }
  }

  SECTION ("constant_exponent") {
    // A rank-0 field of constants, as an expression like Rair/Cpair makes
    auto make_constant = [&](const std::string& name, const double v, const Units& u) {
      Field c(FieldIdentifier(name,FieldLayout::scalar(),u,gn),true);
      c.deep_copy(static_cast<Real>(v));
      c.set_constant();
      c.get_header().get_tracking().update_time_stamp(t0);
      return c;
    };
    auto make = [&](const Field& x, const Field& c, const std::string& invalid) {
      ekat::ParameterList p;
      p.set<std::string>("grid_name",gn);
      p.set<std::string>("base",x.name());
      p.set<std::string>("exponent",c.name());
      p.set<std::string>("invalid",invalid);
      auto d = factory.create("FieldPow",comm,p,grid);
      d->set_input_field(x);
      d->set_input_field(c);
      d->initialize();
      return d;
    };
    auto units_of = [](const std::shared_ptr<AbstractDiagnostic>& d) {
      return d->get().get_header().get_identifier().get_units();
    };

    // A decimal constant, on a dimensionless field. Where q<=0, the result is out of domain
    const auto half = make_constant("half",0.5,none);
    auto diag = make(q,half,"mask");
    diag->compute(t0);
    auto d = diag->get();
    d.sync_to_host();
    d.get_valid_mask().sync_to_host();
    const auto n   = q.get_header().get_identifier().get_layout().size();
    const auto q_h = host_data(q);
    const auto d_h = host_data(d);
    const auto m_h = host_mask(d.get_valid_mask());
    for (int i=0; i<n; ++i) {
      if (q_h[i]>0) {
        REQUIRE (m_h[i]==1);
        REQUIRE (d_h[i]==Approx(std::sqrt(q_h[i])));
      } else {
        REQUIRE (m_h[i]==0);
      }
    }
    REQUIRE (units_of(diag)==none);

    // On a field with units, a decimal is not a fraction (as when it is written down), but an
    // integer is
    REQUIRE_THROWS (make(pm,half,"nan"));
    REQUIRE (units_of(make(pm,make_constant("two",2,none),"nan"))==Pa*Pa);

    // The constant must be dimensionless and unscaled, and not 0
    REQUIRE_THROWS (make(q,make_constant("half_kg",0.5,kg),"nan"));
    REQUIRE_THROWS (make(q,make_constant("zero",0,none),"nan"));
    // ...and finite
    REQUIRE_THROWS (make(q,make_constant("nan_exp",std::numeric_limits<double>::quiet_NaN(),none),"nan"));
    REQUIRE_THROWS (make(q,make_constant("inf_exp",std::numeric_limits<double>::infinity(),none),"nan"));
    // A base made of numeric literals alone has invalid units (see BinaryOp): it is a pure number
    {
      Field lit(FieldIdentifier("lit",q.get_header().get_identifier().get_layout(),Units::invalid(),gn),true);
      randomize_uniform(lit,seed++,1,2);
      lit.get_header().get_tracking().update_time_stamp(t0);
      REQUIRE (units_of(make(lit,half,"nan"))==none);
    }
    // ...and a constant: another field is not, and neither is a constant of another rank
    REQUIRE_THROWS (make(q,pm,"nan"));
    auto pm_const = pm.clone("pm_const");
    pm_const.get_header().get_tracking().update_time_stamp(t0);
    pm_const.set_constant();
    REQUIRE_THROWS (make(q,pm_const,"nan"));

    // A named constant is read when the diag is initialized. These have units
    ekat::ParameterList params;
    params.set<std::string>("grid_name",gn);
    params.set<std::string>("base","q");
    ekat::ParameterList none_given = params;
    params.set<std::string>("exponent","Rgas");
    REQUIRE_THROWS (make_diag(params,q,grid));

    // 'exponent' is required
    REQUIRE_THROWS (factory.create("FieldPow",comm,none_given,grid));
  }

  SECTION ("masked_input") {
    // Masked entries of X are not computed, so they may hold anything, e.g.
    // the fill value, whose cube overflows.
    Field x = q.clone("x",CloneFlags::CopyData);
    x.get_header().get_tracking().update_time_stamp(t0);
    x.create_valid_mask();
    randomize_uniform(x.get_valid_mask(),seed++);
    x.get_valid_mask().sync_to_host();

    constexpr auto fv = constants::fill_value<Real>;
    const auto n = x.get_header().get_identifier().get_layout().size();
    const auto xm_h = host_mask(x.get_valid_mask());
    {
      auto data = x.get_internal_view_data<Real,Host>();
      for (int i=0; i<n; ++i) {
        if (xm_h[i]==0) {
          data[i] = fv;
        }
      }
      x.sync_to_dev();
    }
    const auto x_h = host_data(x);

    // With invalid='nan', the output mask is X's; with invalid='mask', X's AND the domain
    for (std::string invalid : {"nan","mask"}) {
      auto params = make_params(gn,"x","3");
      params.set<std::string>("invalid",invalid);
      auto diag = make_diag(params,x,grid);
      diag->compute(t0);
      auto d = diag->get();
      REQUIRE (d.has_valid_mask());
      d.sync_to_host();
      d.get_valid_mask().sync_to_host();
      const auto d_h = host_data(d);
      const auto m_h = host_mask(d.get_valid_mask());
      for (int i=0; i<n; ++i) {
        REQUIRE (m_h[i]==xm_h[i]);
        if (xm_h[i]) {
          REQUIRE (d_h[i]==Approx(std::pow(x_h[i],Real(3))));
        } else {
          REQUIRE (d_h[i]==fv);
        }
      }
    }

    auto params = make_params(gn,"x","0.5");
    params.set<std::string>("invalid","mask");
    auto diag = make_diag(params,x,grid);
    diag->compute(t0);
    auto d = diag->get();
    d.sync_to_host();
    d.get_valid_mask().sync_to_host();
    const auto d_h = host_data(d);
    const auto m_h = host_mask(d.get_valid_mask());
    for (int i=0; i<n; ++i) {
      const bool valid = xm_h[i]!=0 and x_h[i]>=0;
      REQUIRE (m_h[i]==(valid ? 1 : 0));
      if (valid) {
        REQUIRE (d_h[i]==Approx(std::sqrt(x_h[i])));
      } else {
        REQUIRE (d_h[i]==fv);
      }
    }
  }

  SECTION ("constant_base") {
    // a^X, for a constant a, and X in kg/kg (dimensionless). X takes both signs
    const auto n   = q.get_header().get_identifier().get_layout().size();
    const auto q_h = host_data(q);
    {
      auto diag = make_diag(make_params(gn,"10","q"),q,grid);
      diag->compute(t0);
      auto d = diag->get();
      d.sync_to_host();
      const auto d_h = host_data(d);
      for (int i=0; i<n; ++i) {
        REQUIRE (d_h[i]==Approx(std::pow(Real(10),q_h[i])));
      }
      REQUIRE (d.get_header().get_identifier().get_units()==ekat::units::none);
      REQUIRE_FALSE (d.has_valid_mask());
    }

    // The base can be a physical constant, if it is dimensionless
    REQUIRE_NOTHROW (make_diag(make_params(gn,"o2mmr","q"),q,grid));
    REQUIRE_THROWS (make_diag(make_params(gn,"Rgas","q"),q,grid));

    // The base must be positive, so that the result is always real
    for (const std::string a : {"0","-2"}) {
      REQUIRE_THROWS (make_diag(make_params(gn,a,"q"),q,grid));
    }
    // ...and the field, dimensionless
    REQUIRE_THROWS (make_diag(make_params(gn,"10","pm"),pm,grid));
    // 'invalid' has nothing to do here
    auto p_inv = make_params(gn,"10","q");
    p_inv.set<std::string>("invalid","mask");
    REQUIRE_THROWS (make_diag(p_inv,q,grid));
    // A constant to a constant is a constant (a rank-0 field, as BinaryOp makes), computed on initialization.
    // A number alone stays one, with no units, and a physical constant keeps its units
    auto make_cc = [&](const std::string& a, const std::string& p) {
      auto diag = factory.create("FieldPow",comm,make_params(gn,a,p),grid);
      diag->initialize();
      diag->compute(t0);
      return diag->get();
    };
    {
      auto d = make_cc("2","3");
      REQUIRE (d.rank()==0);
      REQUIRE (d.get_header().is_constant());
      REQUIRE (d.get_view<const Real,Host>()()==Approx(8));
      REQUIRE (d.get_header().get_identifier().get_units()==ekat::units::Units::invalid());
      REQUIRE (make_cc("2","1/3").get_view<const Real,Host>()()==Approx(std::cbrt(Real(2))));
      REQUIRE (make_cc("-8","3").get_view<const Real,Host>()()==Approx(-512));
      auto r = make_cc("Rair","2");
      REQUIRE (r.get_header().get_identifier().get_units()==(J/kg/K)*(J/kg/K));
      REQUIRE (r.get_view<const Real,Host>()()==Approx(physics::Constants<Real>::Rair.value*physics::Constants<Real>::Rair.value));
      // A base that is a rank-0 field of constants, like the one an expression such as Rair/Cpair makes
      Field k(FieldIdentifier("k",FieldLayout({},{}),none,gn),true);
      k.deep_copy(Real(3));
      k.set_constant();
      k.get_header().get_tracking().update_time_stamp(t0);
      auto diag = factory.create("FieldPow",comm,make_params(gn,"k","2"),grid);
      diag->set_input_field(k);
      diag->initialize();
      diag->compute(t0);
      REQUIRE (diag->get().get_view<const Real,Host>()()==Approx(9));
      REQUIRE (diag->get().get_header().is_constant());
      REQUIRE (diag->get().get_header().get_identifier().get_units()==none);
      // A power to a constant that is not defined, or has units that are not
      REQUIRE_THROWS (make_cc("-8","1/3"));
      REQUIRE_THROWS (make_cc("Rair","0.5"));
      REQUIRE_THROWS (make_cc("Rair","Cpair"));
    }
    // A field to a field is not supported
    {
      auto diag = factory.create("FieldPow",comm,make_params(gn,"q","pm"),grid);
      diag->set_input_field(q);
      diag->set_input_field(pm);
      REQUIRE_THROWS (diag->initialize());
    }

    // Masked entries of X are not computed, so they may hold anything, e.g. the fill value,
    // which 10 cannot be raised to
    Field x = q.clone("x",CloneFlags::CopyData);
    x.get_header().get_tracking().update_time_stamp(t0);
    x.create_valid_mask();
    randomize_uniform(x.get_valid_mask(),seed++);
    x.get_valid_mask().sync_to_host();
    constexpr auto fv = constants::fill_value<Real>;
    const auto xm_h = host_mask(x.get_valid_mask());
    {
      auto data = x.get_internal_view_data<Real,Host>();
      for (int i=0; i<n; ++i) {
        if (xm_h[i]==0) {
          data[i] = fv;
        }
      }
      x.sync_to_dev();
    }
    const auto x_h = host_data(x);
    auto diag = make_diag(make_params(gn,"10","x"),x,grid);
    diag->compute(t0);
    auto d = diag->get();
    REQUIRE (d.has_valid_mask());
    d.sync_to_host();
    d.get_valid_mask().sync_to_host();
    const auto d_h = host_data(d);
    const auto m_h = host_mask(d.get_valid_mask());
    for (int i=0; i<n; ++i) {
      REQUIRE (m_h[i]==xm_h[i]);
      if (xm_h[i]) {
        REQUIRE (d_h[i]==Approx(std::pow(Real(10),x_h[i])));
      }
    }
  }
}

} // namespace scream
