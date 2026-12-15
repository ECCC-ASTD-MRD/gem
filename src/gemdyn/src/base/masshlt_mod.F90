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

module masshlt
   use, intrinsic :: iso_fortran_env
   implicit none
   public
   save

   integer :: OMP_max_threads
   real(kind=REAL64),dimension(:,:  ), pointer :: p0_0_8,p0_1_8,p0_dry_0_8,p0_dry_1_8,thread_sum
   real(kind=REAL64),dimension(:    ), pointer :: g_avg_8

   !Per-row partial sums shared by all threads (thread-count independent reductions)
   real(kind=REAL64),dimension(:,:  ), allocatable :: hlt_row_sum_8

contains

   !Allocate hlt_row_sum_8(F_miny:F_maxy,F_ncol) once. Must be called by ALL threads
   !of the parallel region (orphaned SINGLE with implicit barrier).
   subroutine hlt_row_sum_init (F_miny,F_maxy,F_ncol)
      implicit none
      integer, intent(in) :: F_miny,F_maxy,F_ncol
!$omp single
      if (allocated(hlt_row_sum_8)) then
         if (lbound(hlt_row_sum_8,1)/=F_miny .or. ubound(hlt_row_sum_8,1)/=F_maxy &
             .or. size(hlt_row_sum_8,2)<F_ncol) deallocate (hlt_row_sum_8)
      end if
      if (.not.allocated(hlt_row_sum_8)) then
         allocate (hlt_row_sum_8(F_miny:F_maxy,F_ncol))
         hlt_row_sum_8 = 0.d0
      end if
!$omp end single
      return
   end subroutine hlt_row_sum_init

end module masshlt
