!---------------------------------- LICENCE BEGIN -------------------------------
! GEM - Library of kernel routines for the GEM numerical atmospheric model
! Copyright (C) 1990-2010 - Division de Recherche en Prevision Numerique
!                       Environnement Canada
! This library is free software; you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, version 2.1 of the License. This library is
! distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
! without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
! PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
! You should have received a copy of the GNU Lesser General Public License
! along with this library; if not, write to the Free Software Foundation, Inc.,
! 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
!---------------------------------- LICENCE END ---------------------------------

!**s/r psadj_init - Estimate area for Yin-Yang/LAM and Store air mass at initial time for Yin-Yang

      subroutine psadj_init_hlt (F_kount)
      use adz_mem
      use cstv
      use dynkernel_options
      use dyn_fisl_options
      use init_options
      use geomh
      use gmm_geof
      use gmm_pw
      use HORgrid_options
      use mem_tstp
      use lam_options
      use psadjust
      use masshlt
      use rstr
      use ptopo
      use omp_timing
      use omp_lib
      use, intrinsic :: iso_fortran_env
      implicit none

      !arguments
      !---------
      integer, intent(in) :: F_kount

      !object
      !===================================================================================
      !     Estimate area for Yin-Yang/LAM and Store air mass at initial time for Yin-Yang
      !===================================================================================

      include 'mpif.h'
      include 'rpn_comm.inc'
      integer :: err,i,j,comm,dim,dimH,dimV
      logical, save :: done_area_L       = .false.
      logical, save :: done_yy_initial_L = .false.
      real(kind=REAL64), dimension(:,:  ), pointer :: p0_dry_8
      real(kind=REAL64) :: sum_lcl(2),l_avg_8,x_avg_8,gathS(Ptopo_numproc*Ptopo_ncolors)
      real(kind=REAL64) :: row_1_8,row_2_8
      logical :: almost_zero
!$omp threadprivate(done_area_L,done_yy_initial_L)

!
!     ---------------------------------------------------------------
! 
      OMP_max_threads=OMP_get_max_threads()
      dimH= (l_maxx-l_minx+1)*(l_maxy-l_miny+1)
      dimV= (l_maxx-l_minx+1)*(l_maxy-l_miny+1)*l_nk
      p0_1_8(l_minx:l_maxx,l_miny:l_maxy) => WS1_8(    1:) ; dim=dimH
      p0_0_8(l_minx:l_maxx,l_miny:l_maxy) => WS1_8(dim+1:) ; dim=dim+dimH
      thread_sum(1:2,0:OMP_max_threads-1) => WS1_8(dim+1:) ; dim= dim+2*OMP_max_threads
      g_avg_8(1:2) => WS1_8(dim+1:) ; dim= dim+2
      p0_dry_8 => p0_0_8

!$omp single
      if ( Schm_psadj < 0 .and. Schm_psadj > 2) then
         call gem_error(-1,'PSADJ_INIT','PSADJ OPTION NOT VALIDE')
      end if
!$omp end single


      comm = RPN_COMM_comm ('MULTIGRID')

      !Shared per-row partial sums (allocated once, all threads must call)
      call hlt_row_sum_init (l_miny,l_maxy,2)

      !Estimate area
      !-------------
      if (.not.done_area_L) then

      !Row-wise partial sums: result does not depend on the number of OpenMP threads
!$omp do
         do j=1+pil_s,l_nj-pil_n
            row_1_8 = 0.d0
            row_2_8 = 0.d0
            do i=1+pil_w,l_ni-pil_e
               row_1_8 = row_1_8 + geomh_area_mask_8(i,j)
               if (fis0(i,j) > 1.) row_2_8 = row_2_8 + geomh_area_mask_8(i,j)
            end do
            hlt_row_sum_8(j,1) = row_1_8
            hlt_row_sum_8(j,2) = row_2_8
         end do
!$omp end do

!$omp single
         l_avg_8 = 0.d0
         x_avg_8 = 0.d0
         do j=1+pil_s,l_nj-pil_n
            l_avg_8 = l_avg_8 + hlt_row_sum_8(j,1)
            x_avg_8 = x_avg_8 + hlt_row_sum_8(j,2)
         end do
         call MPI_Allgather(l_avg_8,1,MPI_DOUBLE_PRECISION,gathS,1,MPI_DOUBLE_PRECISION,comm,err)
         PSADJ_scale_8 = sum(gathS)

         call MPI_Allgather(x_avg_8,1,MPI_DOUBLE_PRECISION,gathS,1,MPI_DOUBLE_PRECISION,comm,err)
         PSADJ_fact_8  = sum(gathS)/PSADJ_scale_8

         PSADJ_scale_8 = 1.0d0/PSADJ_scale_8

         if (.not.almost_zero(PSADJ_fact_8)) PSADJ_fact_8 = (1.0d0-(1.0d0-PSADJ_fact_8)*Cstv_psadj_8)/PSADJ_fact_8
!$omp end single

         done_area_L = .true.

      end if

      if (Schm_psadj==0) goto 999

      if (.not.Grd_yinyang_L) goto 999

      if (Cstv_dt_8*F_kount <= Iau_period) goto 999

      if (done_yy_initial_L) goto 999

      if (Rstri_rstn_L) goto 999

      done_yy_initial_L = .true.

      !Obtain Wet surface pressure/Pressure Momentum at TIME P
      !-------------------------------------------------------

      !Obtain Surface pressure minus Cstv_pref_8
      !-----------------------------------------
      if (Schm_psadj==1) then
!$omp do
        do j=1+pil_s,l_nj-pil_n
         do i=1+pil_w,l_ni-pil_e
           p0_1_8(i,j) = pw_p0_plus_8(i,j) - Cstv_pref_8
         end do
        end do
!$omp end do
      endif

      !Compute Dry surface pressure at TIME P (Schm_psadj==2)
      !------------------------------------------------------
      if (Schm_psadj==2) then
        call dry_sfc_pressure_hlt_8(p0_dry_8,pw_pm_plus_8,pw_p0_plus_8,Adz_k0t,'P')
!$omp do
        do j=1+pil_s,l_nj-pil_n
         do i=1+pil_w,l_ni-pil_e
            p0_1_8(i,j) = p0_dry_8(i,j) - Cstv_pref_8
         end do
        end do
!$omp end do
      endif


      !Store air mass at initial time
      !------------------------------
      !Row-wise partial sums: result does not depend on the number of OpenMP threads
!$omp do
      do j=1+pil_s,l_nj-pil_n
         row_1_8 = 0.d0
         do i=1+pil_w,l_ni-pil_e
            row_1_8 = row_1_8 + p0_1_8(i,j) * geomh_area_mask_8(i,j)
         end do
         hlt_row_sum_8(j,1) = row_1_8
      end do
!$omp end do

!$omp single
      l_avg_8 = 0.d0
      do j=1+pil_s,l_nj-pil_n
         l_avg_8 = l_avg_8 + hlt_row_sum_8(j,1)
      end do
      call MPI_Allgather(l_avg_8,1,MPI_DOUBLE_PRECISION,gathS,1,MPI_DOUBLE_PRECISION,comm,err)

      PSADJ_g_avg_ps_initial_8 = sum(gathS) * PSADJ_scale_8
!$omp end single

      if (Schm_psadj_print_L) call stat_psadj_hlt(1,"BEFORE DYNSTEP")

  999 continue
!     ---------------------------------------------------------------
!
      return
      end
