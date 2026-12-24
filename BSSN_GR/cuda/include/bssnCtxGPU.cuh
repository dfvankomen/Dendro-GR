/**
 * @file nlsmCtx_cu.cuh
 * @brief BSSN rhs context file for cuda.
 * @version 0.1
 * @date 2022-02-07
 *
 * @copyright Copyright (c) 2022
 *
 */

#pragma once
#include <memory>
#include <vector>

#include "TwoPunctures.h"
#include "bssnChkptSchema.h"
#include "bssn_constraints.h"
#include "bssn_kernels.cuh"
#include "bssnrhs_evar_derivs.cuh"
#include "checkPoint.h"
#include "ctx.h"
#include "dataUtils.h"
#include "dendro.h"
#include "device.h"
#include "device_utils.cuh"
#include "dvec.h"
#include "grDef.h"
#include "grUtils.h"
#ifdef BSSN_GW_USE_DENDROLIB
#include "bssn_gw_adapter.h"  // dendrolib's shared GW extractor
#else
#include "gwExtract.h"  // BSSN-local reference implementation
#endif
#include "mathMeshUtils.h"
#include "meshUtils.h"
#include "mesh_gpu.cuh"
#include "oct2vtk.h"
#include "physcon.h"
#include "refel_const.cuh"
namespace bssn {

enum VL {
    CPU_EV = 0,
    CPU_CV,
    CPU_EV_UZ_IN,
    CPU_EV_UZ_OUT,
    CPU_CV_UZ_IN,
    CPU_CV_UZ_OUT,
    GPU_EV,
    GPU_EV_UZ_IN,
    GPU_EV_UZ_OUT,
    END
};
typedef ot::DVector<DendroScalar, unsigned int> DVec;

class BSSNCtxGPU : public ts::Ctx<BSSNCtxGPU, DendroScalar, unsigned int> {
   protected:
    device::MeshGPU m_mesh_cpu;

    /**@brief: mesh in the device*/
    device::MeshGPU* m_dptr_mesh;

    /**@brief: evolution var (zip)*/
    DVec m_var[VL::END];

    Point m_uiBHLoc[2];
    // velocity from the last update, for the Heun predictor
    Point m_uiBHVel[2];
    bool m_bBHVelValid = false;

    // reusable BH history/kinematics tracker (dendrolib); see CPU BSSNCtx.
    std::unique_ptr<dendro_bh::BHHistory> m_bhHistory;

    BSSN_EVAR_DERIVS* m_deriv_evars                       = nullptr;
    BSSN_EVAR_DERIVS* m_dptr_deriv_evars                  = nullptr;
    DEVICE_REAL* m_deriv_base                             = nullptr;

    static const unsigned int DEVICE_MAX_DERIVS           = 210;
    static const unsigned int DEVICE_RHS_BATCHED_GRAIN_SZ = 4096;
    static const unsigned int DEVICE_RHS_NSTREAMS         = 1;
    static const unsigned int DEVICE_RHS_BLK_SZ           = 13 * 13 * 13;

   private:
    double_t m_dMergeTime       = std::numeric_limits<double_t>::max();
    uint32_t m_uiMergeStep      = std::numeric_limits<uint32_t>::max();
    bool m_bIsBHMerged          = false;

    // where the next checkpoint goes
    ChkptSlot m_chkptSlot;

    bool m_bConstraintsComputed = false;

    // min det(gt) seen before enforcement rescales it, since last write:
    // host side (initial data) and device side (every RK stage)
    double m_dMinDetGt          = std::numeric_limits<double>::max();
    double* m_dptr_min_det      = nullptr;
    // the same min for the state in the last device_to_host_async()
    double m_dMinDetGtCopied    = std::numeric_limits<double>::max();
    bool m_bBHEvolved           = false;

   public:
    /**@brief: default constructor*/
    BSSNCtxGPU(ot::Mesh* pMesh);

    /**@brief: default deconstructor*/
    ~BSSNCtxGPU();

    void prepare_for_next_iter() { m_bBHEvolved = false; }

    dendro_bh::BHHistory& get_bh_history() { return *m_bhHistory; }
    const dendro_bh::BHHistory& get_bh_history() const { return *m_bhHistory; }

    const std::vector<double>& get_bh_loc_time_history() const {
        return m_bhHistory->times();
    }

    void store_bh_loc_history();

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

    /**@brief: initial solution*/
    int initialize();

    int init_grid();

    /**
     * @brief computes the rhs
     *
     * @param in : zipped input
     * @param out : zipped output
     * @param sz  : number of variables.
     * @param time : current time.
     * @return int : status. (0) on success.
     */
    int rhs(DVec* in, DVec* out, unsigned int sz, DendroScalar time);

    /**@brief: function execute before each stage
     * @param sIn: stage var in.
     */
    inline int pre_stage(DVec& sIn) { return 0; }

    /**@brief: function execute after each stage
     * @param sIn: stage var in.
     */
    int post_stage(DVec& sIn);

    /**@brief: function execute before each step*/
    inline int pre_timestep(DVec& sIn) { return 0; }

    /**@brief: function execute after each step*/
    int post_timestep(DVec& sIn);

    /**@brief: function execute after each step*/
    bool is_remesh();

    /**@brief: write to vtu; extract also writes constraints, psi4, BH coords
     * of the state copied by the last device_to_host_async() */
    int write_vtu(bool extract = true);

    /**@brief run the BHaHAHA apparent-horizon solver. Host-side, on the CPU
     * copy of the evolution vars -- caller must have synced it from device. */
    void findAH();

    /**@brief: writes checkpoint*/
    int write_checkpt();

    /**@brief write a full checkpoint to a specific slot index. */
    int write_checkpt_to_slot(unsigned int cpIndex);

    /**@brief: restore from check point*/
    int restore_checkpt();

    /**@brief: should be called for free up the contex memory. */
    int finalize();

    /**@brief: pack and returns the evolution variables to one DVector*/
    DVec& get_evolution_vars();

    /**@brief: pack and returns the evolution variables to one DVector*/
    DVec& get_evolution_vars_cpu();

    /**@brief: pack and returns the constraint variables to one DVector*/
    DVec& get_constraint_vars();

    /**@brief: pack and returns the primitive variables to one DVector*/
    DVec& get_primitive_vars();

    /**@brief: prints any messages to the terminal output. */
    int terminal_output();

    /**@brief: returns the async communication batch size. */
    unsigned int get_async_batch_sz() { return BSSN_ASYNC_COMM_K; }

    /**@brief: returns the number of variables considered when performing
     * refinement*/
    unsigned int get_num_refine_vars() { return BSSN_NUM_REFINE_VARS; }

    /**@brief: return the pointer for containing evolution refinement variable
     * ids*/
    const unsigned int* get_refine_var_ids() {
        return BSSN_REFINE_VARIABLE_INDICES;
    }

    /**@brief return the wavelet tolerance function / value*/
    std::function<double(double, double, double, double* hx)>
    get_wtol_function() {
        double wtol = BSSN_WAVELET_TOL;
        std::function<double(double, double, double, double*)> waveletTolFunc =
            [](double x, double y, double z, double* hx) {
                return bssn::computeWTolDCoords(x, y, z, hx);
            };
        return waveletTolFunc;
    }

    static unsigned int getBlkTimestepFac(unsigned int blev, unsigned int lmin,
                                          unsigned int lmax);

    int grid_transfer(const ot::Mesh* m_new);

    /**@brief copy CPU_EV to GPU_EV on ranks active on pMesh, the mesh both
     * vectors are sized for (in grid_transfer, the new mesh). */
    int host_to_device_sync(const ot::Mesh* pMesh);

    int device_to_host_sync();

    int device_to_host_async(cudaStream_t s);

    int host_to_device_async(cudaStream_t s);

    inline device::MeshGPU*& get_meshgpu_device_ptr() { return m_dptr_mesh; }

    inline device::MeshGPU* get_meshgpu_host_handle() { return &m_mesh_cpu; }

    /** @brief latch the merger; later calls keep the first merge time */
    void set_is_merged(double_t time_merged, uint32_t step_merged) {
        if (m_bIsBHMerged) return;
        m_bIsBHMerged = true;
        set_bh_merge_time(time_merged, step_merged);
    }

    bool is_bh_merged(double tol) const {
        if (m_bIsBHMerged) return true;
        return ((bssn::BSSN_BH_LOC[0] - bssn::BSSN_BH_LOC[1]).abs() < tol);
    };

    /**@biref: evolve bh locations. */
    void evolve_bh_loc();
};
};  // namespace bssn
