// ICON
//
// ---------------------------------------------------------------
// Copyright (C) 2004-2024, DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
// Contact information: icon-model.org
//
// See AUTHORS.TXT for a list of authors
// See LICENSES/ for license information
// SPDX-License-Identifier: BSD-3-Clause
// ---------------------------------------------------------------
//
#include <chrono>
#include <cstdlib>
#include <iostream>

// #include "core/common/graupel.hpp"
#include "core/common/types.hpp"
#include "core/common/utils.hpp"
#include "core/common/constants.hpp"
#include "io/io.hpp"
#include <chrono>

// #define USE_MPI

#ifdef USE_MPI
#include <mpi.h>
#endif

#if defined(__SINGLE_PRECISION) && defined(USE_MPI)
#define MPI_REAL_T MPI_FLOAT
#elif USE_MPI
#define MPI_REAL_T MPI_DOUBLE
#endif

extern "C"
{
    extern void graupel(int *nvec, int *ke, int *ivstart, int *ivend,
                        int *kstart, double *dt, double dz[],
                        double t[], double p[],
                        double rho[], double qv[],
                        double qc[], double qi[],
                        double qr[], double qs[],
                        double qg[], double qnc[],
                        double prr_gsp[], double pri_gsp[], double prs_gsp[],
                        double prg_gsp[], double pflx[], double pre_gsp[]);
}

int main(int argc, char *argv[]) {
    int rank = 0;
    int size = 1;
#ifdef USE_MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
#endif

    // Parameters from the command line
    string file;
    string output_file;
    size_t itime;
    real_t dt, qnc, qnc_1;
    io_muphys::parse_args(file, output_file, itime, dt, qnc, argc, argv);

    // Parameters from the input file
    size_t ncells, nlev;
    array_1d_t<real_t> z, t, p, rho, qv, qc, qi, qr, qs, qg;
    // Local variables
    array_1d_t<real_t> z_local, t_local, p_local, rho_local, qv_local, qc_local, qi_local,
        qr_local, qs_local, qg_local;

    // Pre-calculated parameters
    array_1d_t<real_t> dz;
    array_1d_t<real_t> dz_local;
    // Extra fields required to call graupel
    array_1d_t<real_t> pflx, prr_gsp, pri_gsp, prs_gsp, prg_gsp, pre_gsp;
    array_1d_t<real_t> pflx_local, prr_gsp_local, pri_gsp_local, prs_gsp_local, prg_gsp_local,
        pre_gsp_local;
    // start-end indices
    int kend, kbeg, ivend, ivstart, nvec;

    const string input_file = file;

    if (rank == 0) {
        io_muphys::read_fields(input_file, itime, ncells, nlev, z, t, p, rho, qv, qc,
                                qi, qr, qs, qg);
        utils_muphys::calc_dz(z, dz, ncells, nlev);
    }
    // Broadcast the size of the arrays to all processes
#ifdef USE_MPI
    MPI_Bcast(&ncells, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
    MPI_Bcast(&nlev, 1, MPI_UNSIGNED_LONG, 0, MPI_COMM_WORLD);
#endif

    int *displs = new int[size];
    int *displs_2d = new int[size];
    int *recvcounts = new int[size];
    int *recvcounts_2d = new int[size];

    int ncells_local = ncells / size;
    int remainder = ncells % size;

    for (int i = 0; i < size; ++i) {
        recvcounts[i] = ncells_local;
        if (i < remainder) {
            recvcounts[i]++;
        }
        recvcounts_2d[i] = recvcounts[i] * nlev;

        displs[i] = i * ncells_local + std::min(i, remainder);
        displs_2d[i] = displs[i] * nlev;
    }

    dz_local.resize(recvcounts_2d[rank], ZERO);
    t_local.resize(recvcounts_2d[rank], ZERO);
    rho_local.resize(recvcounts_2d[rank], ZERO);
    p_local.resize(recvcounts_2d[rank], ZERO);
    qv_local.resize(recvcounts_2d[rank], ZERO);
    qc_local.resize(recvcounts_2d[rank], ZERO);
    qi_local.resize(recvcounts_2d[rank], ZERO);
    qr_local.resize(recvcounts_2d[rank], ZERO);
    qs_local.resize(recvcounts_2d[rank], ZERO);
    qg_local.resize(recvcounts_2d[rank], ZERO);

    // Scatter per level
#ifdef USE_MPI
    for (size_t i = 0; i < nlev; ++i) {
        MPI_Scatterv(&dz[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &dz_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&t[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &t_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&rho[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &rho_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&p[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &p_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&qv[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &qv_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&qc[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &qc_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&qi[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &qi_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&qr[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &qr_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&qs[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &qs_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
        MPI_Scatterv(&qg[i * ncells], recvcounts, displs, MPI_REAL_T,
                    &qg_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    0, MPI_COMM_WORLD);
    }
#else
    dz_local = dz;
    t_local = t;
    rho_local = rho;
    p_local = p;
    qv_local = qv;
    qc_local = qc;
    qi_local = qi;
    qr_local = qr;
    qs_local = qs;
    qg_local = qg;
#endif

    prr_gsp.resize(ncells, ZERO);
    pri_gsp.resize(ncells, ZERO);
    prs_gsp.resize(ncells, ZERO);
    prg_gsp.resize(ncells, ZERO);
    pre_gsp.resize(ncells, ZERO);
    pflx.resize(ncells * nlev, ZERO);

    prr_gsp_local.resize(recvcounts[rank], ZERO);
    pri_gsp_local.resize(recvcounts[rank], ZERO);
    prs_gsp_local.resize(recvcounts[rank], ZERO);
    prg_gsp_local.resize(recvcounts[rank], ZERO);
    pre_gsp_local.resize(recvcounts[rank], ZERO);
    pflx_local.resize(recvcounts[rank] * nlev, ZERO);

    kbeg = 1;
    kend = nlev;
    ivstart = 1;
    // ivend = ncells;
    // nvec = ncells;
    ivend = recvcounts[rank];
    nvec = recvcounts[rank];
    qnc_1 = qnc;

    // Bodge qnc
    array_1d_t<real_t> qnc_local(ivend-ivstart, qnc);

    size_t multirun = 0;

    if (std::getenv("MULTI_GRAUPEL")){
        multirun = atoi(std::getenv("MULTI_GRAUPEL"));
    } else {
        multirun = 1;
    }

    if (rank == 0) {
        std::cout << "multirun =" << multirun << std::endl;
    }

    double * dz_ptr  = dz_local.data();
    double * t_ptr   = t_local.data();
    double * rho_ptr = rho_local.data();
    double * p_ptr   = p_local.data();
    double * qv_ptr  = qv_local.data();
    double * qc_ptr  = qc_local.data();
    double * qi_ptr  = qi_local.data();
    double * qr_ptr  = qr_local.data();
    double * qs_ptr  = qs_local.data();
    double * qg_ptr  = qg_local.data();
    double * qnc_ptr = qnc_local.data();
    double * prr_gsp_ptr = prr_gsp_local.data();
    double * pri_gsp_ptr = pri_gsp_local.data();
    double * prs_gsp_ptr = prs_gsp_local.data();
    double * prg_gsp_ptr = prg_gsp_local.data();
    double * pre_gsp_ptr = pre_gsp_local.data();
    double * pflx_ptr = pflx_local.data();

    // std::cout << "dz_local.size()=" << dz_local.size() << std::endl;
    // std::cout << "nvec=" << nvec << " kend=" << kend
    //           << " ivstart=" << ivstart << " ivend=" << ivend << " kbeg=" << kbeg
    //           << " dt=" << dt << std::endl;
    // std::cout << "dz = ";
    // for (double e : dz) {
    //     std::cout << e << ", ";
    // }
    // std::cout << std::endl;

    auto start_time = std::chrono::steady_clock::now();

    for (size_t ii = 0; ii < multirun; ++ii){
        graupel(&nvec, &kend, &ivstart, &ivend, &kbeg,
                &dt, dz_ptr, t_ptr, p_ptr, rho_ptr,
                qv_ptr, qc_ptr, qi_ptr, qr_ptr, qs_ptr, qg_ptr, qnc_ptr,
                prr_gsp_ptr, pri_gsp_ptr, prs_gsp_ptr,
                prg_gsp_ptr, pflx_ptr, pre_gsp_ptr);
    }

    auto end_time = std::chrono::steady_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);

    // Gather the results back to the root process
#ifdef USE_MPI
    for (size_t i = 0; i < nlev; ++i) {
        MPI_Gatherv(&t_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &t[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
        MPI_Gatherv(&qv_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &qv[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
        MPI_Gatherv(&qc_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &qc[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
        MPI_Gatherv(&qi_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &qi[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
        MPI_Gatherv(&qr_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &qr[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
        MPI_Gatherv(&qs_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &qs[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
        MPI_Gatherv(&qg_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &qg[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
    }

    MPI_Gatherv(prr_gsp_local.data(), recvcounts[rank], MPI_REAL_T, prr_gsp.data(),
                recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
    MPI_Gatherv(pri_gsp_local.data(), recvcounts[rank], MPI_REAL_T, pri_gsp.data(),
                recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
    MPI_Gatherv(prs_gsp_local.data(), recvcounts[rank], MPI_REAL_T, prs_gsp.data(),
                recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
    MPI_Gatherv(prg_gsp_local.data(), recvcounts[rank], MPI_REAL_T, prg_gsp.data(),
                recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
    MPI_Gatherv(pre_gsp_local.data(), recvcounts[rank], MPI_REAL_T, pre_gsp.data(),
                recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
    // Gather pflx per level
    for (size_t i = 0; i < nlev; ++i) {
        MPI_Gatherv(&pflx_local[i * recvcounts[rank]], recvcounts[rank], MPI_REAL_T,
                    &pflx[i * ncells], recvcounts, displs, MPI_REAL_T, 0, MPI_COMM_WORLD);
    }
#else
    t = t_local;
    qv = qv_local;
    qc = qc_local;
    qi = qi_local;
    qr = qr_local;
    qs = qs_local;
    qg = qg_local;
    prr_gsp = prr_gsp_local;
    pri_gsp = pri_gsp_local;
    prs_gsp = prs_gsp_local;
    prg_gsp = prg_gsp_local;
    pre_gsp = pre_gsp_local;
    pflx = pflx_local;
#endif

    if (rank == 0) {
        io_muphys::write_fields(output_file, ncells, nlev, t, qv, qc, qi, qr, qs,
                                qg, prr_gsp, pri_gsp, prs_gsp, prg_gsp, pre_gsp, pflx);

        std::cout << "time taken : " << duration.count() << " milliseconds" << std::endl;
    }

    // Finalize MPI
#ifdef USE_MPI
    MPI_Finalize();
#endif

    return 0;
}
