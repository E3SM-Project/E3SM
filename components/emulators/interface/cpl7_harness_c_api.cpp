/**
 * @file cpl7_harness_c_api.cpp
 * @brief C API that lets a CPL7 (MCT) component cap drive one emulator
 *        through the Harness.
 *
 * The cap owns the coupler's attribute vectors. MCT stores them point-major:
 * `rAttr(nflds, lsize)` in Fortran, so field `f` of point `p` is
 * `data[p * nflds + f]` here. The Harness binds one contiguous span per field,
 * so this layer keeps a buffer per coupled field and copies between the two.
 * That arithmetic lives only in `AttrVect`.
 *
 * The emulators here are global models (an SFNO sees every column at once),
 * so the columns of every rank are gathered to the component's root, in
 * global-id order, and the Harness, its emulator and its Python model exist
 * only there. Exports are scattered back. On one rank this is a copy.
 *
 * Every call returns 0 on success, or 1 with a message in `errmsg`, which the
 * cap passes to shr_sys_abort. Nothing throws across the C boundary.
 */

#include "harness.hpp"

#include <emulator.hpp>
#include <emulator_config.hpp>
#include <grid_types.hpp>

#include <mpi.h>

#include <algorithm>
#include <map>
#include <cstring>
#include <iostream>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace e3sm::emulator;

namespace {

std::vector<std::string> split_colons(const char* list) {
  std::vector<std::string> names;
  std::stringstream ss(list == nullptr ? "" : list);
  std::string name;
  while (std::getline(ss, name, ':')) {
    if (!name.empty()) {
      names.push_back(name);
    }
  }
  return names;
}

// An MCT attribute vector seen from C.
// Fields are stored in point-major order (opposite of Fortran), nflds x lsize.
struct AttrVect {
  double* r_attr = nullptr;
  int nflds = 0;
  int lsize = 0;
  std::vector<std::string> names;

  int index(const std::string& name) const {
    const auto it = std::find(names.begin(), names.end(), name);
    return it == names.end() ? -1 : static_cast<int>(it - names.begin());
  }
  void get(int f, std::vector<double>& out) const {
    out.resize(lsize);
    for (int p = 0; p < lsize; ++p) {
      out[p] = data[static_cast<std::size_t>(p) * nflds + f];
    }
  }
  void put(int f, const std::vector<double>& in) {
    for (int p = 0; p < lsize; ++p) {
      data[static_cast<std::size_t>(p) * nflds + f] = in[p];
    }
  }
};

/// Names in `wanted` that `have` lacks, each with the closest names it has.
std::string missing_names(const std::vector<std::string>& wanted,
                          const AttrVect& have, const char* what) {
  std::string msg;
  for (const auto& name : wanted) {
    if (have.index(name) >= 0) {
      continue;
    }
    std::string near;
    for (const auto& h : have.names) {
      // same prefix up to the underscore (Sa_, Faxa_, ...) and a shared letter
      const auto u = name.find('_');
      if (u != std::string::npos && h.compare(0, u + 1, name, 0, u + 1) == 0 &&
          h.find(name.substr(u + 1, 2)) != std::string::npos) {
        near += (near.empty() ? "" : ", ") + h;
      }
    }
    msg += "\n  '" + name + "' is not in " + what +
           (near.empty() ? "" : " (near: " + near + ")");
  }
  return msg;
}

class Cpl7Harness {
public:
  Cpl7Harness(MPI_Comm comm, const std::string& config_path,
              const std::string& plan_path, std::vector<int> gids, int gsize,
              int coupling_dt, AttrVect x2c, AttrVect c2x)
      : comm_(comm), x2c_(std::move(x2c)), c2x_(std::move(c2x)),
        gsize_(gsize) {
    MPI_Comm_rank(comm_, &rank_);
    MPI_Comm_size(comm_, &nranks_);

    // Every rank reads the (small) config to know what to gather
    EmulatorConfig config = read_emulator_config(config_path);
    name_ = config.name;
    for (const auto& f : config.inputs) {
      imports_.push_back(f.name);
    }
    for (const auto& f : config.outputs) {
      exports_.push_back(f.name);
    }
    for (const auto& f : config.inputs) {
      if (f.dimensions != std::vector<std::string>{"column"}) {
        throw std::runtime_error("field '" + f.name +
                                 "' must have dimensions [column] to be "
                                 "coupled through CPL7");
      }
    }
    std::string bad = missing_names(imports_, x2c_, "the coupler's imports") +
                      missing_names(exports_, c2x_, "the coupler's exports");
    if (!bad.empty()) {
      throw std::runtime_error("emulator '" + name_ +
                               "' does not match the coupler's fields:" + bad);
    }
    for (const auto& n : c2x_.names) {
      if (std::find(exports_.begin(), exports_.end(), n) == exports_.end()) {
        unproduced_.push_back(n);
      }
    }

    // Gather layout: counts and displacements by rank, gids to global index
    const int lsize = static_cast<int>(gids.size());
    if (lsize != x2c_.lsize || lsize != c2x_.lsize) {
      throw std::runtime_error("the attribute vectors and the gsMap disagree "
                               "on the number of local columns");
    }
    counts_.resize(nranks_);
    MPI_Gather(&lsize, 1, MPI_INT, counts_.data(), 1, MPI_INT, 0, comm_);
    if (rank_ == 0) {
      displs_.resize(nranks_, 0);
      for (int r = 1; r < nranks_; ++r) {
        displs_[r] = displs_[r - 1] + counts_[r - 1];
      }
      if (displs_.back() + counts_.back() != gsize_) {
        throw std::runtime_error("the ranks hold " +
                                 std::to_string(displs_.back() + counts_.back()) +
                                 " columns of a " + std::to_string(gsize_) +
                                 "-column grid");
      }
      order_.resize(gsize_);
    }
    MPI_Gatherv(gids.data(), lsize, MPI_INT, order_.data(), counts_.data(),
                displs_.data(), MPI_INT, 0, comm_);
    if (rank_ == 0) {
      std::vector<char> seen(gsize_, 0);
      for (int& g : order_) {
        if (g < 1 || g > gsize_ || seen[g - 1]) {
          throw std::runtime_error("global ids are not a permutation of 1.." +
                                   std::to_string(gsize_));
        }
        seen[g - 1] = 1;
        g -= 1; // to a 0-based index
      }
      for (const auto& n : imports_) {
        global_in_[n].assign(gsize_, 0.0);
      }
      for (const auto& n : exports_) {
        global_out_[n].assign(gsize_, 0.0);
      }

      ExternalBindings bindings;
      for (auto& [n, v] : global_in_) {
        bindings.from_external.push_back({n, v});
      }
      for (auto& [n, v] : global_out_) {
        bindings.to_external.push_back({n, v});
      }
      GridDesc grid{.grid_type = 0,
                    .nx = gsize_,
                    .ny = 1,
                    .num_global_columns = gsize_,
                    .num_local_columns = gsize_,
                    .comm = MPI_COMM_SELF,
                    .id = 0,
                    .dimensions = {{.name = "column",
                                    .local_extent = static_cast<std::size_t>(gsize_),
                                    .global_extent = static_cast<std::size_t>(gsize_)}}};
      grid.col_gids.resize(gsize_);
      std::iota(grid.col_gids.begin(), grid.col_gids.end(), 1);

      harness_ = std::make_unique<Harness>();
      harness_->add_bindings(std::move(bindings));
      harness_->add_process(ProcessDescriptor{
          .run_opts = ProcessRunOpts{.dt = static_cast<float>(coupling_dt),
                                     .coupling_interval = 1},
          .grid = std::move(grid),
          .emulator_config = std::move(config)});
      auto coupled_fields = read_coupling_fields_from_yaml(plan_path);
      harness_->initialize(coupled_fields);
    }
  }

  /// One coupling interval starting at (ymd, tod): imports, run, exports.
  void run(int ymd, int tod) {
    std::vector<double> local, global;
    for (const auto& n : imports_) {
      x2c_.get(x2c_.index(n), local);
      gather(local, global);
      if (rank_ == 0) {
        auto& dst = global_in_.at(n);
        for (int i = 0; i < gsize_; ++i) {
          dst[order_[i]] = global[i];
        }
      }
    }
    on_root([&] {
      harness_->export_from_external();
      harness_->run_process(name_, ymd, tod);
      harness_->import_to_external();
    });
    for (const auto& n : exports_) {
      if (rank_ == 0) {
        const auto& src = global_out_.at(n);
        global.resize(gsize_);
        for (int i = 0; i < gsize_; ++i) {
          global[i] = src[order_[i]];
        }
      }
      scatter(global, local);
      c2x_.put(c2x_.index(n), local);
    }
  }

  /// The emulator's state, for an exact restart (written by the root)
  void write_restart(const std::string& path) {
    on_root([&] { harness_->get_process<Emulator>(name_).write_restart(path); });
  }
  void read_restart(const std::string& path) {
    on_root([&] { harness_->get_process<Emulator>(name_).read_restart(path); });
  }

  std::string summary() const {
    std::string s = "emulator '" + name_ + "' on " + std::to_string(nranks_) +
                    " rank(s), " + std::to_string(gsize_) + " columns; " +
                    std::to_string(imports_.size()) + " imports, " +
                    std::to_string(exports_.size()) + " exports";
    if (!unproduced_.empty()) {
      s += "; exported as zero (not produced):";
      for (const auto& n : unproduced_) {
        s += " " + n;
      }
    }
    return s;
  }

private:
  /// Runs f on the root; every rank throws together, with the root's message
  template <typename F> void on_root(F&& f) {
    int failed = 0;
    std::string error;
    if (rank_ == 0) {
      try {
        f();
      } catch (const std::exception& e) {
        failed = 1;
        error = e.what();
      }
    }
    MPI_Bcast(&failed, 1, MPI_INT, 0, comm_);
    if (failed) {
      int len = static_cast<int>(error.size());
      MPI_Bcast(&len, 1, MPI_INT, 0, comm_);
      error.resize(len);
      MPI_Bcast(error.data(), len, MPI_CHAR, 0, comm_);
      throw std::runtime_error(error);
    }
  }

  void gather(const std::vector<double>& local, std::vector<double>& global) {
    if (rank_ == 0) {
      global.resize(gsize_);
    }
    MPI_Gatherv(local.data(), static_cast<int>(local.size()), MPI_DOUBLE,
                global.data(), counts_.data(), displs_.data(), MPI_DOUBLE, 0,
                comm_);
  }
  void scatter(const std::vector<double>& global, std::vector<double>& local) {
    local.resize(x2c_.lsize);
    MPI_Scatterv(global.data(), counts_.data(), displs_.data(), MPI_DOUBLE,
                 local.data(), static_cast<int>(local.size()), MPI_DOUBLE, 0,
                 comm_);
  }

  MPI_Comm comm_;
  int rank_ = 0, nranks_ = 1;
  AttrVect x2c_, c2x_;
  int gsize_;
  std::string name_;
  std::vector<std::string> imports_, exports_, unproduced_;
  std::vector<int> counts_, displs_, order_;
  std::map<std::string, std::vector<double>> global_in_, global_out_;
  std::unique_ptr<Harness> harness_;
};

int fail(const std::exception& e, char* errmsg, int errlen) {
  // The cap's abort message may be cut short (Python tracebacks are long), so
  // the whole message also goes to stderr, which lands in the run's log
  std::cerr << "emulator_cpl7: " << e.what() << std::endl;
  if (errmsg != nullptr && errlen > 0) {
    std::strncpy(errmsg, e.what(), static_cast<std::size_t>(errlen - 1));
    errmsg[errlen - 1] = '\0';
  }
  return 1;
}

} // namespace

extern "C" {

/**
 * Creates the harness for one CPL7 component.
 * @param f_comm      the component's communicator (Fortran handle)
 * @param config_path emulator_config.yaml
 * @param plan_path   coupling_plan.yaml
 * @param lsize, gids this rank's columns and their global ids (1-based)
 * @param gsize       number of global columns
 * @param x2c_fields, x2c, x2c_nflds  colon-separated import field list and
 *                    the import attribute vector's rAttr
 * @param c2x_fields, c2x, c2x_nflds  the same for exports
 * @param handle      the harness, on success
 */
int emulator_cpl7_init(void *handle, int f_comm, const char* config_path,
                       const char* plan_path, int lsize, const int* gids,
                       int gsize, int coupling_dt, const char* x2c_fields,
                       double* x2c_rattr, int x2c_nflds, const char* c2x_fields,
                       double* c2x_rattr, int c2x_nflds, char* errmsg, int errlen) {
  try {
    AttrVect in{x2c_rattr, x2c_nflds, lsize, split_colons(x2c_fields)};
    AttrVect out{c2x_rattr, c2x_nflds, lsize, split_colons(c2x_fields)};
    if (static_cast<int>(in.names.size()) != x2c_nflds ||
        static_cast<int>(out.names.size()) != c2x_nflds) {
      throw std::runtime_error("the field lists and the attribute vectors "
                               "disagree on the number of fields (was a "
                               "field list truncated?)");
    }
    *handle = new Cpl7Harness(MPI_Comm_f2c(f_comm), config_path, plan_path,
                              std::vector<int>(gids, gids + lsize), gsize,
                              coupling_dt, std::move(in), std::move(out));
    return 0;
  } catch (const std::exception& e) {
    *handle = nullptr;
    return fail(e, errmsg, errlen);
  }
}

int emulator_cpl7_run(void* handle, int ymd, int tod, char* errmsg,
                      int errlen) {
  try {
    static_cast<Cpl7Harness*>(handle)->run(ymd, tod);
    return 0;
  } catch (const std::exception& e) {
    return fail(e, errmsg, errlen);
  }
}

/// Saves the emulator's state to `path` (written on the component's root).
int emulator_cpl7_write_restart(void* handle, const char* path, char* errmsg,
                                int errlen) {
  try {
    static_cast<Cpl7Harness*>(handle)->write_restart(path);
    return 0;
  } catch (const std::exception& e) {
    return fail(e, errmsg, errlen);
  }
}

/// Restores what emulator_cpl7_write_restart saved.
int emulator_cpl7_read_restart(void* handle, const char* path, char* errmsg,
                               int errlen) {
  try {
    static_cast<Cpl7Harness*>(handle)->read_restart(path);
    return 0;
  } catch (const std::exception& e) {
    return fail(e, errmsg, errlen);
  }
}

/// A one-line description for the component log.
void emulator_cpl7_summary(void* handle, char* out, int len) {
  const std::string s = static_cast<Cpl7Harness*>(handle)->summary();
  std::strncpy(out, s.c_str(), static_cast<std::size_t>(len - 1));
  out[len - 1] = '\0';
}

/// Destroys the harness, which finalizes the emulator and its model.
void emulator_cpl7_finalize(void* handle) {
  delete static_cast<Cpl7Harness*>(handle);
}

} // extern "C"
