module graupel_iface
  use mo_aes_graupel, only: graupel_init, graupel_run, graupel_finalize
  implicit none
  public :: graupel

  integer, parameter :: wp = 8

  contains

    subroutine graupel(nvec, ke, ivstart, ivend, kstart, &
         dt, dz, t, p, rho, qv, qc, qi, qr, qs, qg, qnc, &
         prr_gsp, pri_gsp, prs_gsp, prg_gsp, pflx, pre_gsp) &
         bind(C, name="graupel")
      use, intrinsic :: iso_c_binding

      use serde

      implicit none

      integer(kind=c_int), intent(in) :: nvec, ke, ivstart, ivend, kstart
      real(kind=c_double), intent(in) :: dt
      real(kind=c_double), dimension(ivend,ke), intent(in) :: dz, rho, p
      real(kind=c_double), dimension(ivend,ke), intent(inout) :: t
      real(kind=c_double), dimension(ivend,ke), intent(inout) :: qv, qc, qi, qr, qs, qg
      real(kind=c_double), dimension(ivend), intent(in) :: qnc
      real(kind=c_double), dimension(ivend,ke), intent(out) :: pflx
      real(kind=c_double), dimension(ivend), intent(out) :: prr_gsp, pri_gsp, prs_gsp, prg_gsp, pre_gsp

      call tic()
      if(generation == 1) then
         call serialize(at("nvec.data", asis = .true.), nvec)
         call serialize(at("ke.data", asis = .true.), ke)
         call serialize(at("ivstart.data", asis = .true.), ivstart)
         call serialize(at("ivend.data", asis = .true.), ivend)
         call serialize(at("kstart.data", asis = .true.), kstart)

         call serialize(at("dt.data", asis = .true.), dt)
         call serialize(at("dz.data", asis = .true.), dz)
         call serialize(at("t.data", asis = .true.), t)
         call serialize(at("p.data", asis = .true.), p)
         call serialize(at("rho.data", asis = .true.), rho)
         call serialize(at("qv.data", asis = .true.), qv)
         call serialize(at("qc.data", asis = .true.), qc)
         call serialize(at("qi.data", asis = .true.), qi)
         call serialize(at("qr.data", asis = .true.), qr)
         call serialize(at("qs.data", asis = .true.), qs)
         call serialize(at("qg.data", asis = .true.), qg)
         call serialize(at("qnc.data", asis = .true.), qnc)

         call serialize(at("prr_gsp.data", asis = .true.), prr_gsp)
         call serialize(at("pri_gsp.data", asis = .true.), pri_gsp)
         call serialize(at("prs_gsp.data", asis = .true.), prs_gsp)
         call serialize(at("prg_gsp.data", asis = .true.), prg_gsp)
         call serialize(at("pflx.data", asis = .true.), pflx)
         call serialize(at("pre_gsp.data", asis = .true.), pre_gsp)

         call serialize_global_data(at("global_data.data", asis = .true.));
      endif

      !$ACC DATA COPYIN (dz, p, rho, qnc) &
      !$ACC      COPY   (t, qv, qc, qi, qr, qs, qg) &
      !$ACC      COPYOUT(prr_gsp, pri_gsp, prs_gsp, prg_gsp, pflx, pre_gsp)
      call graupel_run(nvec, ke, ivstart, ivend, kstart, &
           dt, dz, t, p, rho, qv, qc, qi, qr, qs, qg, qnc, &
           prr_gsp, pri_gsp, prs_gsp, prg_gsp, pflx, pre_gsp)
      !$ACC END DATA

      if(generation == 1) then
         call serialize(at("t.after.data", asis = .true.), t)
         call serialize(at("qv.after.data", asis = .true.), qv)
         call serialize(at("qc.after.data", asis = .true.), qc)
         call serialize(at("qi.after.data", asis = .true.), qi)
         call serialize(at("qr.after.data", asis = .true.), qr)
         call serialize(at("qs.after.data", asis = .true.), qs)
         call serialize(at("qg.after.data", asis = .true.), qg)
         call serialize(at("prr_gsp.after.data", asis = .true.), prr_gsp)
         call serialize(at("pri_gsp.after.data", asis = .true.), pri_gsp)
         call serialize(at("prs_gsp.after.data", asis = .true.), prs_gsp)
         call serialize(at("prg_gsp.after.data", asis = .true.), prg_gsp)
         call serialize(at("pflx.after.data", asis = .true.), pflx)
         call serialize(at("pre_gsp.after.data", asis = .true.), pre_gsp)
      endif

    end subroutine graupel
end module graupel_iface
