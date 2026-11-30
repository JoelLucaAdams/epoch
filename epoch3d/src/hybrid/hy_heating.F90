! Copyright (C) 2010-2015 Keith Bennett <K.Bennett@warwick.ac.uk>
! Copyright (C) 2009-2012 Chris Brady <C.S.Brady@warwick.ac.uk>
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
!------------------------------------------------------------------------------
!
! hy_heating.F90
!
! This module contains the scripts related to changing the background
! temperatures.

MODULE hy_heating
#ifdef HYBRID

  USE hy_shared
  USE hy_tables

  IMPLICIT NONE

  ! Inverse volumetric electron heat capacity [K m^3 / J]: the rise in Te per
  ! unit energy density deposited in a cell. Zero in cells with no solid.
  REAL(num), PRIVATE, ALLOCATABLE :: inv_vol_heat_cap(:,:,:)

  REAL(num), PRIVATE, PARAMETER :: c_hy_equil = &
      2.0_num/3.0_num*(2.0_num*pi*kb)**(-1.5_num) * q0**4 * SQRT(m0)/epsilon0**2

  REAL(num), PRIVATE :: idx, idy, idz

CONTAINS

  SUBROUTINE setup_heating

    ! Precalculate useful variables for speed

    idx = 1.0_num/dx
    idy = 1.0_num/dy
    idz = 1.0_num/dz

  END SUBROUTINE setup_heating



  SUBROUTINE get_heat_capacity

    ! Calculates the inverse volumetric electron heat capacity of each cell.
    ! Each solid has a heat capacity per electron C, in units of kB, from the
    ! model set by heat_capacity_model in its solid block:
    !
    !   davies (default): the fit of Davies, et al, (2002). Phys. Rev. E,
    !     65(2), 026407
    !     C = 0.3 + 1.2*T'*(2.2 + T')/(1.1 + T')^2
    !     Where T' = Z^(-4/3) * Te * kB / q0, as Te in this code is in K
    !
    !   table: the solid's heat capacity table gives its volumetric electron
    !     heat capacity C_V = kB*ne*C [J/K/m^3] at the solid's mass density
    !     [kg/m^3] and Te [K]
    !
    ! For compound targets, the volumetric heat capacity of a cell is
    ! approximated as kB * [Sum(ne)]**2 / Sum(ne/C), where Sum refers to the sum
    ! over all solids in the cell. For a table, ne/C = kB*ne**2/C_V. We store
    ! the inverse of this, which converts a deposited energy density into a
    ! rise in Te. It is set to zero in cells with no solid, so vacuum cells are
    ! never heated.
    !
    ! All arrays here are recalculated every step and deallocated in
    ! clear_heat_capacity, so the load balancer never needs to remap them

    REAL(num), ALLOCATABLE :: sum_ne(:,:,:), sum_ne_over_c(:,:,:)
    REAL(num) :: ne, t_prime, c, rho_mass, cv
    INTEGER :: i_sol, ix, iy, iz

    ALLOCATE(sum_ne(1-ng:nx+ng,1-ng:ny+ng,1-ng:nz+ng))
    ALLOCATE(sum_ne_over_c(1-ng:nx+ng,1-ng:ny+ng,1-ng:nz+ng))
    sum_ne = 0.0_num
    sum_ne_over_c = 0.0_num

    ! Cycle through solids and add their contributions to Sum(ne) and
    ! Sum(ne/C). A solid with no electrons in a cell adds nothing there, so its
    ! table is never looked up at zero density
    DO i_sol = 1, solid_count
      ASSOCIATE (sol => solid_array(i_sol))
        DO iz = 1-ng, nz+ng
          DO iy = 1-ng, ny+ng
            DO ix = 1-ng, nx+ng

              ne = sol%el_density(ix,iy,iz)
              IF (ne <= 0.0_num) CYCLE
              sum_ne(ix,iy,iz) = sum_ne(ix,iy,iz) + ne

              ! Table lookup
              IF (sol%hc_model == c_hc_table) THEN
                rho_mass = sol%ion_density(ix,iy,iz) * sol%mass_no * amu
                cv = interp_trilinear(sol%heat_capacity_table, &
                    (/ rho_mass, hy_te(ix,iy,iz), 0.0_num /))
                sum_ne_over_c(ix,iy,iz) = sum_ne_over_c(ix,iy,iz) &
                    + kb * ne**2 / cv
              ELSE
                ! Davies fit
                t_prime = sol%z_prime * hy_te(ix,iy,iz)
                c = 0.3_num + 1.2_num * t_prime &
                    * (2.2_num + t_prime)/(1.1_num + t_prime)**2
                sum_ne_over_c(ix,iy,iz) = sum_ne_over_c(ix,iy,iz) + ne / c
              END IF
            END DO
          END DO
        END DO
      END ASSOCIATE
    END DO

    ! Inverse volumetric heat capacity, Sum(ne/C) / [Sum(ne)]**2 / kB, avoiding
    ! the division by zero in vacuum cells
    ALLOCATE(inv_vol_heat_cap(1-ng:nx+ng,1-ng:ny+ng,1-ng:nz+ng))
    DO iz = 1-ng, nz+ng
      DO iy = 1-ng, ny+ng
        DO ix = 1-ng, nx+ng
          IF (sum_ne(ix,iy,iz) > c_tiny) THEN
            inv_vol_heat_cap(ix,iy,iz) = &
                (sum_ne_over_c(ix,iy,iz) / sum_ne(ix,iy,iz)) &
                / (kb * sum_ne(ix,iy,iz))
          ELSE
            inv_vol_heat_cap(ix,iy,iz) = 0.0_num
          END IF
        END DO
      END DO
    END DO

    DEALLOCATE(sum_ne, sum_ne_over_c)

  END SUBROUTINE get_heat_capacity



  SUBROUTINE ionisation_heating(de, part_x, part_y, part_z)

    ! The current particle has deposited energy dE into the solid, at position
    ! (part_x, part_y, part_z), due to ionisation energy loss. The energy is
    ! given to the cell containing the particle (ignoring particle shape), and
    ! converted to a temperature increase using that cell's heat capacity:
    !
    ! dT = (Energy change per unit vol.) * Sum(ne/C) / [Sum(ne)]**2 / kB
    !
    ! Using the heat capacity of the cell which receives the energy (rather
    ! than one interpolated over the particle shape) conserves energy, and
    ! avoids sampling the undefined heat capacity of neighbouring vacuum cells.
    ! Energy deposited in a vacuum cell is lost.

    REAL(num), INTENT(IN) :: de, part_x, part_y, part_z
    INTEGER :: ix, iy, iz

    ! Find the cell containing the particle
#ifdef PARTICLE_SHAPE_TOPHAT
    ix = FLOOR(part_x * idx) + 1
    iy = FLOOR(part_y * idy) + 1
    iz = FLOOR(part_z * idz) + 1
#else
    ix = FLOOR(part_x * idx + 0.5_num) + 1
    iy = FLOOR(part_y * idy + 0.5_num) + 1
    iz = FLOOR(part_z * idz + 0.5_num) + 1
#endif

    ! Convert deposited energy to energy density, and add the resulting
    ! temperature increase to Te
    hy_te(ix,iy,iz) = hy_te(ix,iy,iz) &
        + de * idx * idy * idz * inv_vol_heat_cap(ix,iy,iz)

  END SUBROUTINE ionisation_heating



  SUBROUTINE ohmic_heating

    ! Calculates the Ohmic heating of the simulation grid, as described by
    ! Davies, et al, (2002). Phys. Rev. E, 65(2), 026407. At this point in the
    ! simulation, we are at the end of a timestep, with E evaluated in the
    ! middle of this timestep. Assuming this is the average electric field over
    ! the timestep, we have a power disspiation of R*I**2, which is equivalent
    ! to a power density of J**2.(resistivity)
    !
    !  dT = (Power density) * dt  * Sum(ne/C) / [Sum(ne)]**2 / kB
    !
    ! inv_vol_heat_cap = Sum(ne/C) / [Sum(ne)]**2 / kB

    REAL(num) :: j2
    INTEGER :: ix, iy, iz

    ! Loop over all grid points to find temperature change
    DO iz = 1, nz
      DO iy = 1, ny
        DO ix = 1, nx

          ! Tb is a cell-centred variable, but J has stagger - need to average
          j2 = 0.25_num * ((jbx(ix,iy,iz) + jbx(ix-1,iy,iz))**2 &
              + (jby(ix,iy,iz) + jby(ix,iy-1,iz))**2 &
              + (jbz(ix,iy,iz) + jbz(ix,iy,iz-1))**2)

          ! Calculate Ohmic heating, skipping vacuum cells (where resistivity
          ! may be infinite, giving an Inf*0 NaN)
          IF (inv_vol_heat_cap(ix,iy,iz) > 0.0_num) THEN
            hy_te(ix,iy,iz) = hy_te(ix,iy,iz) &
                + j2 * resistivity(ix,iy,iz) * dt * inv_vol_heat_cap(ix,iy,iz)
          END IF
        END DO
      END DO
    END DO

  END SUBROUTINE ohmic_heating



  SUBROUTINE clear_heat_capacity

    ! De-allocate the heat capacity array, once heating and thermal
    ! equilibration have used it. This is recalculated each time-step anyway,
    ! so there's no need to save and resize it in the load balancer

    DEALLOCATE(inv_vol_heat_cap)

  END SUBROUTINE clear_heat_capacity



  SUBROUTINE thermal_equilibration

    ! Calculates transfer of thermal energy between electrons and ions using the
    ! thermal equilibration rate, from Spitzer (1962) - "Physics of Fully
    ! Ionized Gases", Second Edition, number 3, Interscience Tracts on Physics &
    ! Astronomy. Available for free on
    ! https://openlibrary.org/books/OL5856372M/Physics_of_fully_ionized_gases
    ! (last accessed 05/July/2020)
    !
    ! The thermal rate of change is taken to be the ratio of e-ion temperature
    ! difference to equilibration time (eq. 5-30), where equilibration time is
    ! also given (eq. 5-31). Note that these equations have been converted to SI
    ! for use in EPOCH
    !
    ! For reference:
    ! c_hy_equil = 2/3 * (2*pi*kb)**-3/2 * q0**4 * SQRT(m0)/eps0**2
    !
    ! Each solid in a cell gives the temperatures its own exchange model
    ! predicts, and the cell takes their mean, weighted by each solid's
    ! fraction of the cell's ions (solid%weight).
    !
    ! A solid with energy_exchange_model = table takes the coupling factor
    ! G = |Q| / |Te - Ti| [W/m^3/K] from its table (the file holds the
    ! exchange power Q [W/m^3], converted in exchange_rate_to_coupling), at
    ! its weight times the cell's total mass density. The energy per unit
    ! volume G*|Ti - Te|*dt flows from the hotter species to the colder one,
    ! capped at the amount that brings both to the same temperature. It is
    ! converted to temperature changes with the electron heat capacity used for
    ! heating (inv_vol_heat_cap) and an ideal-gas ion heat capacity, 3/2*kB*ni

    INTEGER :: ix, iy, iz, i_sol
    REAL(num) :: eq_zst, eq_cou_log, eq_a, eq_te, eq_ti, eq_ni, eq_mi
    REAL(num) :: temp_diff, eq_term, dte_fac, dti_fac
    REAL(num) :: weight, rho_mass, inv_cv_e, inv_cv_i, e_ex
    REAL(num) :: te_sol, ti_sol, te_new, ti_new

    DO iz = 1,nz
      DO iy = 1,ny
        DO ix = 1,nx

          ! No exchange in cells with no solid
          rho_mass = cell_mass_density(ix,iy,iz)
          IF (rho_mass <= 0.0_num) CYCLE

          ! Copy out grid variables for clarity
          eq_te = hy_te(ix,iy,iz)
          eq_ti = hy_ti(ix,iy,iz)
          temp_diff = eq_ti - eq_te

          te_new = 0.0_num
          ti_new = 0.0_num
          DO i_sol = 1, solid_count
            weight = solid_array(i_sol)%weight(ix,iy,iz)
            IF (weight <= 0.0_num) CYCLE

            IF (solid_array(i_sol)%exchange_model == c_exchange_table) THEN
              ! Inverse volumetric heat capacities [K m^3 / J]
              inv_cv_e = inv_vol_heat_cap(ix,iy,iz)
              inv_cv_i = 1.0_num / (1.5_num * kb * ion_ni(ix,iy,iz))

              ! Energy per unit volume given to the electrons [J/m^3]: the
              ! coupling factor G [W/m^3/K] times temp_diff*dt, which also
              ! gives the direction, capped at the amount that brings both
              ! species to the same temperature, temp_diff/(1/C_e + 1/C_i)
              e_ex = temp_diff * MIN(dt * interp_trilinear( &
                  solid_array(i_sol)%exchange_table, &
                  (/ weight * rho_mass, eq_te, eq_ti /)), &
                  1.0_num / (inv_cv_e + inv_cv_i))

              te_sol = eq_te + e_ex * inv_cv_e
              ti_sol = eq_ti - e_ex * inv_cv_i
            ELSE
              eq_zst = ion_charge(ix,iy,iz)
              eq_cou_log = ion_cou_log(ix,iy,iz)
              eq_a = ion_a(ix,iy,iz)
              eq_ni = ion_ni(ix,iy,iz)
              eq_mi = eq_a * amu

              eq_term = c_hy_equil * eq_ni * eq_cou_log &
                  * SQRT(eq_mi/(eq_te*eq_mi + eq_ti*m0)**3)

              ! To prevent over-shooting, cap the temperature change at half
              ! the temperature difference
              dte_fac = MIN(dt * eq_term * eq_zst**2, 0.5_num)
              dti_fac = MIN(dt * eq_term * eq_zst**3, 0.5_num)

              te_sol = eq_te + dte_fac * temp_diff
              ti_sol = eq_ti - dti_fac * temp_diff
            END IF

            te_new = te_new + weight * te_sol
            ti_new = ti_new + weight * ti_sol
          END DO

          ! Apply temperature change
          hy_te(ix,iy,iz) = te_new
          hy_ti(ix,iy,iz) = ti_new

        END DO
      END DO
    END DO

    CALL field_bc(hy_te, ng)
    CALL field_bc(hy_ti, ng)

  END SUBROUTINE thermal_equilibration

#endif
END MODULE hy_heating
