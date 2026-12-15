#ifndef SCREAM_PRESCRIBED_CHEMISTRY_HPP
#define SCREAM_PRESCRIBED_CHEMISTRY_HPP

#include "share/atm_process/atmosphere_process.hpp"

namespace scream
{

class DataInterpolation;

/*
 * The class responsible to handle the prescribed trace gas species
*/

class SPC : public AtmosphereProcess
{
public:
  // Constructors
  SPC (const ekat::Comm& comm, const ekat::ParameterList& params);

  // The type of subcomponent
  AtmosphereProcessType type () const { return AtmosphereProcessType::Physics; }

  // The name of the subcomponent
  std::string name () const { return "spc"; }

  // Set the grid
  void create_requests ();

protected:

  // The three main overrides for the subcomponent
  void initialize_impl (const RunType run_type);
  void run_impl        (const double dt);
  void finalize_impl   () { /* Nothing to do */ }

  std::shared_ptr<const AbstractGrid>   m_model_grid;

  std::shared_ptr<DataInterpolation>    m_3d_data_interpolation;
  std::shared_ptr<DataInterpolation>    m_0d_data_interpolation;

  // Names of the gas species read from the 3d (time,ncol,lev) and 0d (time) input files
  std::vector<std::string> m_3d_gas_species;
  std::vector<std::string> m_0d_gas_species;

  // number of vertical levels
  int m_nlev;
  int m_0d_ngas;

  // 0d time-interpolated global-mean vmr for each 0d species
  std::vector<Field>  m_0d_fields;
  Field               m_lat;
}; // class SPC

} // namespace scream

#endif // SCREAM_SPC_HPP
