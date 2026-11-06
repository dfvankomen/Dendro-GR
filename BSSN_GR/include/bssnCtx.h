/**
 * @file bssnCtx.h
 * @author Milinda Fernando
 * @brief Application context class for solving the Einstein equations in BSSNKO
 * formulation.
 * @version 0.1
 * @date 2019-12-20
 *
 * @copyright Copyright (c) 2019, University of Utah.
 *
 */

#pragma once
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <limits>
#include <memory>
#include <tuple>

#include "TwoPunctures.h"
#include "aeh.h"
#include "bssn_constraints.h"
#include "checkPoint.h"
#include "ctx.h"
#include "lts.h"
#include "dataUtils.h"
#include "grDef.h"
#include "grUtils.h"
#ifdef BSSN_GW_USE_DENDROLIB
#include "bssn_gw_adapter.h"  // dendrolib's shared GW extractor
#else
#include "gwExtract.h"  // BSSN-local reference implementation
#endif
#include "mathMeshUtils.h"
#include "oct2vtk.h"
#include "parUtils.h"
#include "parameters.h"
#include "physcon.h"
#include "rhs.h"

namespace bssn {

/** @brief smoothing modes avail for LTS recomended for LTS time stepping. */
enum LTS_SMOOTH_MODE { KO = 0, WEIGHT_FUNC };
enum VL {
    CPU_EV = 0,
    CPU_CV,
    CPU_EV_UZ_IN,
    CPU_EV_UZ_OUT,
    CPU_CV_UZ_IN,
    GPU_EV,
    GPU_EV_UZ_IN,
    GPU_EV_UZ_OUT,
    END
};
typedef ot::DVector<DendroScalar, unsigned int> DVec;

class BSSNCtx : public ts::Ctx<BSSNCtx, DendroScalar, unsigned int> {
   protected:
    /** @brief: evolution var (zip)*/
    DVec m_var[VL::END];

    Point m_uiBHLoc[2];
    // velocity from the last update, for the Heun predictor
    Point m_uiBHVel[2];
    bool m_bBHVelValid = false;
    bool m_uiIsLabelled = false;
    // DENDRO_REMESH_KEEP_SFC=1: the SFC mesh the current labelled mesh was
    // built from, kept as the next remesh test's twin
    ot::Mesh* m_keptSFC          = nullptr;
    const ot::Mesh* m_keptSFCFor = nullptr;
    // WAMR flags go onto the labelled mesh verbatim (one-hop remesh test)
    bool m_bRemeshRawFlags       = false;
    bool m_bLastTwinKept         = false;

    /**@brief LTS: puncture motion integrated at the block cadence from
     * pre_timestep_blk, since one evolve() is a whole coarse step. each rank
     * integrates on its own from the state of the last evolve_bh_loc, using
     * the best of its blocks whose padded box holds the puncture: the block
     * holding it, else the one it is least far outside of. evolve_bh_loc takes
     * the rank that got furthest with the least time spent outside its blocks,
     * and covers the time that is left with one update from the zipped vector.
     * x, v, t = state after the latest update, px, pv, pt = before it (a better
     * block at the same time redoes it).*/
    struct LtsBHTrack {
        bool init    = false;
        double x[3]  = {0, 0, 0}, v[3] = {0, 0, 0}, t = 0;
        double px[3] = {0, 0, 0}, pv[3] = {0, 0, 0}, pt = 0;
        double dist  = -1;  // how far outside the source block, -1 = no update
        double h     = 0;   // grid spacing of the source block
        int blk      = -1;
        // time covered by updates read from padding, and that of the latest
        double bad = 0, pendBad = 0;
    };
    LtsBHTrack m_ltsBH[2];
    void lts_track_bh_blk(const DendroScalar* in, unsigned int local_blk_id,
                          DendroScalar blk_time);

    // reusable BH history/kinematics tracker + latest per-horizon QoIs
    std::unique_ptr<dendro_bh::BHHistory> m_bhHistory;

   private:
    // TODO: move these into the main Ctx object and have the remesh logic work
    // there

    DendroIntL m_uiGlobalMeshElements;
    DendroIntL m_uiGlobalGridPoints;
    bool m_uiWroteGridInfoHeader = false;

    double_t m_dMergeTime        = std::numeric_limits<double_t>::max();
    uint32_t m_uiMergeStep       = std::numeric_limits<uint32_t>::max();
    bool m_bIsBHMerged           = false;

    bool m_bConstraintsComputed  = false;

    // min det(gt) seen before enforcement rescales it, since last write
    double m_dMinDetGt           = std::numeric_limits<double>::max();
    bool m_bBHEvolved            = false;

#ifdef DENDRO_USE_NEW_DERIVS
    /** @brief: per-thread pool of object-based derivatives (dendrolib); one
     * clone per OpenMP thread (so the RHS block loop can thread), bridged to the
     * C-style function pointers via bssn::BSSN_DERIVS_POOL. */
    std::vector<std::unique_ptr<dendroderivs::DendroDerivatives>> m_derivs_pool;
#endif

   public:
    /// LTS: the block hooks may run concurrently. Enforcement is per block,
    /// the min det(gt) record and the puncture tracker update shared state in
    /// their own critical sections.
    static constexpr bool lts_thread_safe = true;

    /** @brief: rebuild the per-thread deriv pool + pre-build deriv state for the
     * current mesh. Call after every remesh (the threaded RHS must not lazily
     * create deriv state -- races). No-op without DENDRO_USE_NEW_DERIVS. */
    void reinit_derivs_pool();

    /** @brief: default constructor*/
    BSSNCtx(ot::Mesh* pMesh);

    /** @brief: default deconstructor*/
    ~BSSNCtx();

    void prepare_for_next_iter() {
        // make sure some things are ready for the next iteration
        m_bConstraintsComputed = false;
        m_bBHEvolved           = false;
    }

    /** @brief access the BH history / kinematics tracker */
    dendro_bh::BHHistory& get_bh_history() { return *m_bhHistory; }
    const dendro_bh::BHHistory& get_bh_history() const { return *m_bhHistory; }

    const std::vector<double>& get_bh_loc_time_history() const {
        return m_bhHistory->times();
    }

    const std::vector<double>& get_bh_angle_history() const {
        return m_bhHistory->angle_history();
    }

    /** @brief get bh locations*/
    const Point& get_bh0_loc() const { return m_uiBHLoc[0]; }
    const Point& get_bh1_loc() const { return m_uiBHLoc[1]; }

    /** @brief get the merge time */
    const double_t& get_bh_merge_time() const { return m_dMergeTime; }
    const uint32_t& get_bh_merge_step() const { return m_uiMergeStep; }

    /** @brief update the BH merge time */
    void set_bh_merge_time(double_t merge_time, uint32_t merge_step) {
        m_dMergeTime       = merge_time;
        m_uiMergeStep      = merge_step;

        // and then set the global variable
        BSSN_BH_MERGE_TIME = m_dMergeTime;
        BSSN_BH_MERGE_STEP = m_uiMergeStep;
    }

    /**
     * @brief sets time adaptive offset
     * @param tadapoffst
     */
    void set_time_adap_offset(unsigned int tadapoffst) {
        BSSN_LTS_TS_OFFSET = tadapoffst;
    }

    /** @brief : returns the time adaptive offset value*/
    unsigned int get_time_adap_offset() { return BSSN_LTS_TS_OFFSET; }

    /** @brief: initial solution and grid convergence calls init_grid()*/
    int initialize();

    /** @brief: initialize the grid, solution. */
    int init_grid();

    /**
     * @brief computes the BSSN rhs
     *
     * @param in : zipped input
     * @param out : zipped output
     * @param sz  : number of variables.
     * @param time : current time.
     * @return int : status. (0) on success.
     */
    int rhs(DVec* in, DVec* out, unsigned int sz, DendroScalar time);

    /**
     * @brief computes AEH expansion function on the spacelike hypersurface.
     *
     * @param in : zipped input
     * @param out : zipped output
     * @param sz  : number of variables.
     * @param time : current time.
     * @return int : status. (0) on success.
     */
    int aeh_expansion(const Point& origin, aeh::AEH_VARS* m_aeh_vars,
                      DVec& aeh_f, DVec& aeh_h, const DendroScalar* const rlim);

    int rhs_blk(const DendroScalar* in, DendroScalar* out, unsigned int dof,
                unsigned int local_blk_id, DendroScalar blk_time);

    int pre_stage_blk(DendroScalar* in, unsigned int dof,
                      unsigned int local_blk_id, DendroScalar blk_time);

    int post_stage_blk(DendroScalar* in, unsigned int dof,
                       unsigned int local_blk_id, DendroScalar blk_time);

    int pre_timestep_blk(DendroScalar* in, unsigned int dof,
                         unsigned int local_blk_id, DendroScalar blk_time);

    int post_timestep_blk(DendroScalar* in, unsigned int dof,
                          unsigned int local_blk_id, DendroScalar blk_time);

    /// Rebuilds the per-mesh data after the mesh object changed: the
    /// derivative workspace and pool and the grid size; after a remesh
    /// (`remeshed`) also the finest spacing, the step size, the output
    /// frequencies and the constraint variables. Collective: yes.
    void on_mesh_changed(bool remeshed);

    /// Geometry of local block `blk` in the BSSN domain.
    ts::BlockView block_view(unsigned int blk) const;

    /// Pointwise constraint enforcement on a block-local buffer (the whole
    /// padded block, the interior of a boundary block); records the smallest
    /// det(gt) of the interior seen before enforcement. Thread-safe: yes.
    void enforce_blk(DendroScalar* in, unsigned int dof, unsigned int blk);

    /**
     * @brief: function execute before each stage
     * @param sIn: stage var in.
     */
    inline int pre_stage(DVec& sIn) { return 0; }

    /** @brief: function execute after each stage
     * @param sIn: stage var in.
     */
    int post_stage(DVec& sIn);

    /** @brief: function execute before each step*/
    inline int pre_timestep(DVec& sIn) { return 0; }

    /** @brief: function execute after each step*/
    int post_timestep(DVec& sIn);

#ifdef BSSN_RK_FUSE
    /** @brief: RK stage input out = base + sum_j cf[j]*src[j] with the
     * constraint enforcement fused into the same pass.*/
    int rk_stage_input(const DVec& base, unsigned int n, const DendroScalar* cf,
                       const DVec* const* src, DVec& out);

    /** @brief: RK final combine y += sum_j cf[j]*src[j], enforcement fused.*/
    int rk_combine(unsigned int n, const DendroScalar* cf,
                   const DVec* const* src, DVec& y);

    /** @brief: shared kernel for the two above, local nodes only.*/
    void rk_fused_enforce(const DendroScalar* base, unsigned int n,
                          const DendroScalar* cf, const DVec* const* src,
                          DVec& out);
#endif

    /** @brief: function execute after each step*/
    bool is_remesh();

    /** @brief: write to vtu. */
    int write_vtu();

    /** @brief: extract the constraints, saves to file */
    int extract_constraints();

    /** @brief: extract the gravitational waves, saves to file */
    int extract_gravitational_waves();

    /** @brief: write bh coords */
    int write_bh_coords();

    /** @brief: writes checkpoint; slot 0 / 1 picks the file set, -1 alternates
     * on the step count */
    int write_checkpt(int slot = -1);

    /**@brief: which stepper drives this context (a step is a coarse step
     * under LTS, so a checkpoint only restores under the stepper that wrote it)*/
    static void set_subcycled(bool lts) { s_iSubcycled = lts ? 1 : 0; }
    static int s_iSubcycled;
    int m_iRestoredSlot = -1;

    /**@brief write a full checkpoint to a specific slot index. */
    int write_checkpt_to_slot(unsigned int cpIndex);

    /** @brief: restore from check point*/
    int restore_checkpt();

    /** @brief: the slot restore_checkpt restored (-1 before any restore) */
    int restored_checkpt_slot() const { return m_iRestoredSlot; }

    /** @brief: should be called for free up the contex memory. */
    int finalize();

    void compute_constraint_variables();

    /** @brief: pack and returns the evolution variables to one DVector*/
    DVec& get_evolution_vars();

    /** @brief: pack and returns the constraint variables to one DVector*/
    DVec& get_constraint_vars();

    /** @brief: pack and returns the primitive variables to one DVector*/
    DVec& get_primitive_vars();

    /** @brief: prints any messages to the terminal output. */
    int terminal_output();

    /**
     * @brief: writes information about the simulation to a .dat file
     *
     * Some of the information saved here:
     *   - Step
     *   - Wall Time from last step
     *   - Simulation time ( t / M)
     *   - Active communicator size
     *   - Number of mesh elements
     *   - Current dt
     */
    void write_grid_summary_data();

    /** @brief: returns the async communication batch size. */
    unsigned int get_async_batch_sz() { return bssn::BSSN_ASYNC_COMM_K; }

    /** @brief: returns the number of variables considered when performing
     * refinement*/
    unsigned int get_num_refine_vars() { return BSSN_NUM_REFINE_VARS; }

    /** @brief: return the pointer for containing evolution refinement variable
      ids */
    const unsigned int* get_refine_var_ids() {
        return BSSN_REFINE_VARIABLE_INDICES;
    }

    /** @brief return the wavelet tolerance function / value*/
    std::function<double(double, double, double, double* hx)>
    get_wtol_function() {
        double wtol = BSSN_WAVELET_TOL;
        std::function<double(double, double, double, double*)> waveletTolFunc =
            [](double x, double y, double z, double* hx) {
                return bssn::computeWTolDCoords(x, y, z, hx);
            };
        return waveletTolFunc;
    }

    /** @brief computes the LTS TS offset based on the eta damping.*/
    unsigned int compute_lts_ts_offset();

    /** @biref: evolve bh locations. */
    void evolve_bh_loc();

    /**
     * @brief LTS smooth mode.
     *
     * @param sIn : time synced evolution vector.
     * @param mode : smoothing mode.
     */
    void lts_smooth(DVec sIn, LTS_SMOOTH_MODE mode);

    /**
     * @brief tells the BSSN CTX that it is merged
     *
     * @param time_merged : time that the merge occured
     *
     * Note that once the internal variable m_bIsBHMerged is set, this function
     * will not update the merge time again.
     */
    void set_is_merged(double_t time_merged, uint32_t step_merged) {
        if (m_bIsBHMerged) {
            return;
        }
        dendro::logger::info(
            "Black holes are merged, setting is merged inside BSSNCtx");

        m_bIsBHMerged = true;
        set_bh_merge_time(time_merged, step_merged);
    }

    /** @brief: return true if the BH are merged. */
    bool is_bh_merged(double tol) const {
        if (m_bIsBHMerged) {
            return true;
        }

        return ((bssn::BSSN_BH_LOC[0] - bssn::BSSN_BH_LOC[1]).abs() < tol);
    };

    int grid_transfer(const ot::Mesh* m_new);

    // ---- repartitioning (BSSN_WITH_GRAPH_PARTITIONING) ----
    /**@brief move the evolution data and the working buffers onto a freshly
     * built labelled mesh and take ownership of it. no-op without the flag.*/
    int swap_to_graph_partition(ot::Mesh* graphMesh, bool labelled = true);

    /**@brief labelled mesh -> SFC mesh with the same elements (state moved);
     * the remesh test and the remesh run on SFC. false if not labelled*/
    bool to_sfc_partition();
    /**@brief once, after the initial data: if BSSN_PARTITIONING_METHOD != 0
     * build a relabelled twin of the SFC mesh and swap to it. returns true if
     * the mesh changed (the caller then re-syncs the stepper).*/
    bool maybe_apply_partitioning();
    /**@brief true once the evolution mesh carries a non-SFC labelling.*/
    bool is_labelled() const { return m_uiIsLabelled; }

    /**@brief one-hop is on (DENDRO_REMESH_ONEHOP, default on) and the remesh
     * test can run on the labelled mesh (WAMR refinement mode)*/
    bool onehop_ready() const;
    /**@brief SFC twin of the labelled mesh: the kept one (K1) if it is this
     * mesh's, else a fresh one. collective; the caller owns the result*/
    ot::Mesh* take_sfc_twin(bool withBlocks);
    /**@brief hand back a twin that take_sfc_twin returned, unused*/
    void return_sfc_twin(ot::Mesh* twin);
    /**@brief remesh test on the labelled mesh: raw WAMR flags, sibling rule
     * on the twin (filterRefineFlagsOnSFC). true if the mesh changes*/
    bool is_remesh_labelled(ot::Mesh* twin);
    /**@brief remesh test and remesh with the test on the labelled mesh
     * (DENDRO_REMESH_ONEHOP, call only when onehop_ready()): remeshed, the
     * values move once (remesh_onehop); not remeshed, the mesh is relabelled
     * as the SFC round trip does. ends with on_mesh_changed; the caller
     * re-syncs the stepper. collective. true if the octree changed*/
    bool remesh_if_needed_onehop(unsigned int grain_sz, double ld_tol,
                                 unsigned int sf_k);
    /**@brief one-hop remesh: flags and ReMesh on the twin (consumed), the
     * labelled successor from its result, field values moved once
     * (Mesh::oneHopTransfer). collective*/
    void remesh_onehop(ot::Mesh* twin, unsigned int grain_sz, double ld_tol,
                       unsigned int sf_k);

    /**@brief DENDRO_LTS_RANK_WORK=1: print per-rank block right-hand-side totals*/
    void lts_rank_work_report();

    void calculate_full_grid_size();

    void store_bh_loc_history();

    void findAH() {
        // make sure only active meshes calculate
        if (!m_uiMesh->isActive()) return;

        DVec& m_evar     = m_var[VL::CPU_EV];
        DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];

        m_uiMesh->readFromGhostBegin(m_evar.get_vec_ptr(), m_evar.get_dof());
        m_uiMesh->readFromGhostEnd(m_evar.get_vec_ptr(), m_evar.get_dof());

        // force a synchronization
        this->unzip(m_evar, m_evar_unz, BSSN_ASYNC_COMM_K);

        DendroScalar* eVar[bssn::BSSN_NUM_VARS];
        m_evar.to_2d(eVar);

        std::vector<Point> bh_locations;

        if (bssn::BSSN_ID_TYPE == 0 || bssn::BSSN_ID_TYPE == 1) {
            bh_locations.push_back(bssn::BSSN_BH_LOC[0]);
            bh_locations.push_back(bssn::BSSN_BH_LOC[1]);
        }

        AEH::ah_bah->find_horizons(m_uiMesh, (const double**)eVar,
                                   m_uiTinfo._m_uiStep, m_uiTinfo._m_uiT,
                                   bh_locations);

        // mirror the latest QoIs into the history object (find_horizons already
        // broadcast them to all active ranks)
        if (m_bhHistory) {
            for (unsigned int h = 0; h < AEH::ah_bah->get_num_horizons(); ++h)
                m_bhHistory->set_horizon_qoi(h,
                                             AEH::ah_bah->get_horizon_qoi(h));
        }
    }
};

}  // end of namespace bssn
