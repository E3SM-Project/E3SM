/********************************************************************************
 * HOMMEXX 1.0: Copyright of Sandia Corporation
 * This software is released under the BSD license
 * See the file 'COPYRIGHT' in the HOMMEXX/src/share/cxx directory
 *******************************************************************************/

#ifndef KERNEL_VARIABLES_HPP
#define KERNEL_VARIABLES_HPP

#include "Types.hpp"
#include "kokkos_utils.hpp"

namespace Homme {

struct KernelVariables {
private:
  struct TeamInfo {

    template<typename ExecSpaceType>
    static
    KOKKOS_INLINE_FUNCTION
    typename std::enable_if<!std::is_same<ExecSpaceType,HommexxGPU>::value &&
                            !std::is_same<ExecSpaceType,Hommexx_OpenMP>::value,
                            int
                           >::type
    get_team_idx (const int /*team_size*/, const int /*league_rank*/)
    {
      // Slot 0 is right only if a single team runs at a time (e.g. Serial).
      // Kokkos::Threads runs teams concurrently, so all teams would share
      // slot 0. It is not supported.
      static_assert(!std::is_same<ExecSpaceType,Hommexx_Threads>::value,
                    "Error! KernelVariables does not support Kokkos::Threads.\n");
      return 0;
    }

#ifdef HOMMEXX_ENABLE_GPU
    template <typename ExecSpaceType>
    static KOKKOS_INLINE_FUNCTION typename std::enable_if<
        OnGpu<ExecSpaceType>::value, int>::type
    get_team_idx(const int /*team_size*/, const int league_rank) {
      return league_rank;
    }
#endif // HOMMEXX_ENABLE_GPU

#ifdef KOKKOS_ENABLE_OPENMP
    template<typename ExecSpaceType>
    static
    KOKKOS_INLINE_FUNCTION
    typename std::enable_if<std::is_same<ExecSpaceType,Kokkos::OpenMP>::value,int>::type
    get_team_idx (const int team_size, const int /*league_rank*/)
    {
      // Kokkos puts consecutive threads into the same team. It splits the
      // pool into pool/team_size teams of pool/(pool/team_size) threads each,
      // which is more than team_size if team_size does not divide the pool
      // (see HostThreadTeamData::organize_team). TeamUtils<OpenMP> uses the
      // same grouping. Inside a Kokkos OpenMP kernel, omp_get_num_threads()
      // is the pool size.
      const int pool = omp_get_num_threads();
      const int num_teams = pool / team_size;
      const int team_alloc = num_teams > 0 ? pool / num_teams : team_size;
      return omp_get_thread_num() / team_alloc;
    }
#endif
  };

public:

  KOKKOS_INLINE_FUNCTION
  KernelVariables(const TeamMember &team_in)
      : team(team_in)
      , ie(team_in.league_rank())
      , iq(-1)
      , team_idx(TeamInfo::get_team_idx<ExecSpace>(team_in.team_size(),team_in.league_rank()))
      , team_utils(nullptr)
  {
    // Nothing to be done here
  }

  KOKKOS_INLINE_FUNCTION
  KernelVariables(const TeamMember &team_in, const TeamUtils<ExecSpace>& utils)
      : team(team_in)
      , ie(team_in.league_rank())
      , iq(-1)
#ifdef HOMMEXX_CUDA_SHARE_BUFFER
      , team_idx(utils.get_workspace_idx(team_in))
      , team_utils(&utils)
#else
      , team_idx(TeamInfo::get_team_idx<ExecSpace>(team_in.team_size(),team_in.league_rank()))
      , team_utils(nullptr)
#endif
  {
    // Nothing to be done here
  }

  KOKKOS_INLINE_FUNCTION
  KernelVariables(const TeamMember &team_in, const int qsize)
      : team(team_in)
      , ie(team_in.league_rank() / qsize)
      , iq(team_in.league_rank() % qsize)
      , team_idx(TeamInfo::get_team_idx<ExecSpace>(team_in.team_size(),team_in.league_rank()))
      , team_utils(nullptr)
  {
    // Nothing to be done here
  }

  KOKKOS_INLINE_FUNCTION
  KernelVariables(const TeamMember &team_in, const int qsize, const TeamUtils<ExecSpace>& utils)
      : team(team_in)
      , ie(team_in.league_rank() / qsize)
      , iq(team_in.league_rank() % qsize)
#ifdef HOMMEXX_CUDA_SHARE_BUFFER
      , team_idx(utils.get_workspace_idx(team_in))
      , team_utils(&utils)
#else
      , team_idx(TeamInfo::get_team_idx<ExecSpace>(team_in.team_size(),team_in.league_rank()))
      , team_utils(nullptr)
#endif
  {
    // Nothing to be done here
  }

#ifdef HOMMEXX_CUDA_SHARE_BUFFER
  KOKKOS_INLINE_FUNCTION
  ~KernelVariables() {
    if (team_utils != nullptr) {
      team_utils->release_workspace_idx(team, team_idx);
    }
  }
#endif

  template <typename Primitive, typename Data>
  KOKKOS_INLINE_FUNCTION Primitive *allocate_team() const {
    ScratchView<Data> view(team.team_scratch(0));
    return view.data();
  }

  template <typename Primitive, typename Data>
  KOKKOS_INLINE_FUNCTION Primitive *allocate_thread() const {
    ScratchView<Data> view(team.thread_scratch(0));
    return view.data();
  }

  KOKKOS_INLINE_FUNCTION
  static size_t shmem_size(int team_size) {
    size_t mem_size = 0 * team_size;
    return mem_size;
  }

  const TeamMember &team;

  KOKKOS_FORCEINLINE_FUNCTION void team_barrier() const {
    team.team_barrier();
  }

  int ie, iq;
  const int team_idx;
  const TeamUtils<ExecSpace>* team_utils;
}; // KernelVariables

} // Homme

#endif // KERNEL_VARIABLES_HPP
