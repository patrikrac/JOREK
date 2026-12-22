!> Impurity data for the weak form, on the host and on the device.
!!
!! The ADAS and coronal equilibrium data (imp_adas, imp_cor) are derived types with allocatable components,
!! which cannot be used in device code. The tables needed by the weak form are copied into plain arrays here.
!! The interpolation is the same as in interpolate_coronal and mod_openadas (bilinear in log10(ne), log10(Te)).
module mod_impurity_tables

  implicit none

  private
  public :: init_impurity_tables, coronal_state, radiation_rate, n_charge, has_ionisation_energy
  public :: gas_species, main_impurity_mass, gas_other, gas_D2, gas_Ar, gas_Ne

  !> @name Gas types with known properties, see gas_species
  integer, parameter :: gas_other = 0
  integer, parameter :: gas_D2    = 1
  integer, parameter :: gas_Ar    = 2
  integer, parameter :: gas_Ne    = 3

  !> @name Indices of the radiation coefficients in rad_table
  integer, parameter :: i_plt = 1
  integer, parameter :: i_prb = 2

  !> @name Coronal equilibrium, last index: species
  integer, allocatable :: n_charge(:)            !< Atomic number
  integer, allocatable :: cor_n_dens(:)          !< Number of density points
  integer, allocatable :: cor_n_temp(:)          !< Number of temperature points
  real*8,  allocatable :: cor_dens(:,:)          !< log10 density (m^-3)
  real*8,  allocatable :: cor_temp(:,:)          !< log10 temperature (K)
  real*8,  allocatable :: cor_frac(:,:,:,:)      !< Charge state fractions (charge, density, temperature)
  real*8,  allocatable :: cor_frac_T(:,:,:,:)    !< Temperature derivative of the fractions
  real*8,  allocatable :: cor_mean(:,:,:,:)      !< Average charge, its first and second T derivative, radiated power
  logical, allocatable :: has_ionisation_energy(:) !< Are ionisation energies available?
  real*8,  allocatable :: ion_energy(:,:)        !< Energy to ionise from the neutral to a charge state (eV)

  !> @name Radiation coefficients PLT and PRB, last indices: coefficient, species
  integer, allocatable :: rad_n_dens(:,:)        !< Number of density points (0: no data)
  integer, allocatable :: rad_n_temp(:,:)        !< Number of temperature points
  real*8,  allocatable :: rad_dens(:,:,:)        !< log10 density (m^-3)
  real*8,  allocatable :: rad_temp(:,:,:)        !< log10 temperature (K)
  real*8,  allocatable :: rad_table(:,:,:,:,:)   !< log10 coefficient (charge, density, temperature)

  !$omp declare target (n_charge, cor_n_dens, cor_n_temp, cor_dens, cor_temp, cor_frac, cor_frac_T, cor_mean, ion_energy, has_ionisation_energy)
  !$omp declare target (rad_n_dens, rad_n_temp, rad_dens, rad_temp, rad_table)

  contains

  !> Copy the ADAS and coronal equilibrium data into the tables and map them to the device.
  subroutine init_impurity_tables(adas, cor)

    use mod_openadas, only: ADF11_all
    use mod_coronal,  only: coronal

    implicit none

    ! --- Routine parameters
    type(ADF11_all), intent(in) :: adas(:)
    type(coronal),   intent(in) :: cor(:)

    ! --- Local variables
    integer :: n_species, n_Z, n_dens, n_temp, is, iz

    call del_impurity_tables()

    n_species = size(cor)
    n_Z    = maxval(cor(:)%n_Z)
    n_dens = 1
    n_temp = 1
    do is = 1, n_species
      n_dens = max(n_dens, size(cor(is)%density))
      n_temp = max(n_temp, size(cor(is)%temperature))
    end do

    allocate(n_charge(n_species), cor_n_dens(n_species), cor_n_temp(n_species))
    allocate(cor_dens(n_dens,n_species), cor_temp(n_temp,n_species))
    allocate(cor_frac(0:n_Z,n_dens,n_temp,n_species), cor_frac_T(0:n_Z,n_dens,n_temp,n_species))
    allocate(cor_mean(4,n_dens,n_temp,n_species), ion_energy(0:n_Z,n_species), has_ionisation_energy(n_species))
    cor_dens = 0.d0;  cor_temp   = 0.d0
    cor_frac = 0.d0;  cor_frac_T = 0.d0
    cor_mean = 0.d0;  ion_energy = 0.d0

    do is = 1, n_species
      n_charge(is)   = cor(is)%n_Z
      cor_n_dens(is) = size(cor(is)%density)
      cor_n_temp(is) = size(cor(is)%temperature)
      n_dens = cor_n_dens(is)
      n_temp = cor_n_temp(is)
      cor_dens(1:n_dens,is) = cor(is)%density
      cor_temp(1:n_temp,is) = cor(is)%temperature
      do iz = 0, n_charge(is)
        cor_frac  (iz,1:n_dens,1:n_temp,is) = cor(is)%Z   (:,:,iz)
        cor_frac_T(iz,1:n_dens,1:n_temp,is) = cor(is)%Z_1T(:,:,iz)
      end do
      cor_mean(1,1:n_dens,1:n_temp,is) = cor(is)%Z_avg_CE
      cor_mean(2,1:n_dens,1:n_temp,is) = cor(is)%Z_avg_1T_CE
      cor_mean(3,1:n_dens,1:n_temp,is) = cor(is)%Z_avg_2T_CE
      cor_mean(4,1:n_dens,1:n_temp,is) = cor(is)%Prad
      has_ionisation_energy(is) = allocated(adas(is)%ionisation_energy)
      if (has_ionisation_energy(is)) then
        do iz = 1, n_charge(is)
          ion_energy(iz,is) = ion_energy(iz-1,is) + adas(is)%ionisation_energy(iz)
        end do
      end if
    end do

    ! --- Radiation coefficients
    n_dens = 1
    n_temp = 1
    do is = 1, n_species
      if (allocated(adas(is)%PLT%GRC)) then
        n_dens = max(n_dens, size(adas(is)%PLT%density))
        n_temp = max(n_temp, size(adas(is)%PLT%temperature))
      end if
      if (allocated(adas(is)%PRB%GRC)) then
        n_dens = max(n_dens, size(adas(is)%PRB%density))
        n_temp = max(n_temp, size(adas(is)%PRB%temperature))
      end if
    end do

    allocate(rad_n_dens(2,n_species), rad_n_temp(2,n_species))
    allocate(rad_dens(n_dens,2,n_species), rad_temp(n_temp,2,n_species))
    allocate(rad_table(0:n_Z,n_dens,n_temp,2,n_species))
    rad_n_dens = 0
    rad_n_temp = 0
    rad_dens   = 0.d0
    rad_temp   = 0.d0
    rad_table  = 0.d0
    do is = 1, n_species
      call set_radiation_table(adas(is)%PLT, i_plt, is)
      call set_radiation_table(adas(is)%PRB, i_prb, is)
    end do

#ifdef USE_GPU
    !$omp target enter data map(always, to: n_charge, cor_n_dens, cor_n_temp, cor_dens, cor_temp, &
    !$omp                                   cor_frac, cor_frac_T, cor_mean, ion_energy, has_ionisation_energy)
    !$omp target enter data map(always, to: rad_n_dens, rad_n_temp, rad_dens, rad_temp, rad_table)
#endif

  end subroutine init_impurity_tables



  !> Copy one radiation coefficient; without data its number of points stays zero.
  subroutine set_radiation_table(coefficient, i_rad, is)

    use mod_openadas, only: ADF11

    implicit none

    ! --- Routine parameters
    type(ADF11), intent(in) :: coefficient
    integer,     intent(in) :: i_rad        !< i_plt or i_prb
    integer,     intent(in) :: is           !< Species

    ! --- Local variables
    integer :: n_dens, n_temp, iz

    if (.not. allocated(coefficient%GRC)) return

    n_dens = size(coefficient%density)
    n_temp = size(coefficient%temperature)
    rad_n_dens(i_rad,is) = n_dens
    rad_n_temp(i_rad,is) = n_temp
    rad_dens(1:n_dens,i_rad,is) = coefficient%density
    rad_temp(1:n_temp,i_rad,is) = coefficient%temperature
    do iz = 0, n_charge(is)
      rad_table(iz,1:n_dens,1:n_temp,i_rad,is) = coefficient%GRC(:,:,iz)
    end do

  end subroutine set_radiation_table



  subroutine del_impurity_tables()

    implicit none

    if (.not. allocated(n_charge)) return
#ifdef USE_GPU
    !$omp target exit data map(delete: n_charge, cor_n_dens, cor_n_temp, cor_dens, cor_temp, &
    !$omp                              cor_frac, cor_frac_T, cor_mean, ion_energy, has_ionisation_energy)
    !$omp target exit data map(delete: rad_n_dens, rad_n_temp, rad_dens, rad_temp, rad_table)
#endif
    deallocate(n_charge, cor_n_dens, cor_n_temp, cor_dens, cor_temp, cor_frac, cor_frac_T, cor_mean, ion_energy, has_ionisation_energy)
    deallocate(rad_n_dens, rad_n_temp, rad_dens, rad_temp, rad_table)

  end subroutine del_impurity_tables



  !> Interval of an ascending grid that contains x (the first or last one if x is outside) and position in it.
  pure subroutine locate(n, grid, x, i, w)
#ifdef USE_GPU
    !$omp declare target
#endif

    implicit none

    ! --- Routine parameters
    integer, intent(in)  :: n
    real*8,  intent(in)  :: grid(n)
    real*8,  intent(in)  :: x
    integer, intent(out) :: i    !< x is between grid(i) and grid(i+1)
    real*8,  intent(out) :: w    !< (x - grid(i)) / (grid(i+1) - grid(i))

    ! --- Local variables
    integer :: upper, middle

    i     = 1
    upper = n
    do while (upper - i > 1)
      middle = (i + upper) / 2
      if (x >= grid(middle)) then
        i = middle
      else
        upper = middle
      end if
    end do
    w = (x - grid(i)) / (grid(i+1) - grid(i))

  end subroutine locate



  !> Charge state quantities of an impurity in coronal equilibrium. The derivatives are with respect to Te in K.
  pure subroutine coronal_state(is, density, temperature, Z_avg, dZ_avg_dT, d2Z_avg_dT2, E_ion, dE_ion_dT, Z2, dZ2_dT)
#ifdef USE_GPU
    !$omp declare target
#endif

    implicit none

    ! --- Routine parameters
    integer, intent(in)  :: is                                !< Species
    real*8,  intent(in)  :: density                           !< log10 density in m^-3
    real*8,  intent(in)  :: temperature                       !< log10 electron temperature in K
    real*8,  intent(out) :: Z_avg, dZ_avg_dT, d2Z_avg_dT2     !< Average charge
    real*8,  intent(out) :: E_ion, dE_ion_dT                  !< Average ionisation energy (eV)
    real*8,  intent(out) :: Z2, dZ2_dT                        !< Average of the squared charge

    ! --- Local variables
    integer :: i, j, iz
    real*8  :: wn, wt, c11, c21, c12, c22, p, dp_dT, p_sum

    call locate(cor_n_dens(is), cor_dens(:,is), &
                min(max(density, cor_dens(1,is)), cor_dens(cor_n_dens(is),is)), i, wn)
    call locate(cor_n_temp(is), cor_temp(:,is), &
                min(max(temperature, cor_temp(1,is)), cor_temp(cor_n_temp(is),is)), j, wt)
    c11 = (1.d0-wn) * (1.d0-wt)
    c21 = wn        * (1.d0-wt)
    c12 = (1.d0-wn) * wt
    c22 = wn        * wt

    Z_avg       = c11*cor_mean(1,i,j,is) + c21*cor_mean(1,i+1,j,is) + c12*cor_mean(1,i,j+1,is) + c22*cor_mean(1,i+1,j+1,is)
    dZ_avg_dT   = c11*cor_mean(2,i,j,is) + c21*cor_mean(2,i+1,j,is) + c12*cor_mean(2,i,j+1,is) + c22*cor_mean(2,i+1,j+1,is)
    d2Z_avg_dT2 = c11*cor_mean(3,i,j,is) + c21*cor_mean(3,i+1,j,is) + c12*cor_mean(3,i,j+1,is) + c22*cor_mean(3,i+1,j+1,is)

    p_sum = 0.d0
    E_ion = 0.d0;  dE_ion_dT = 0.d0
    Z2    = 0.d0;  dZ2_dT    = 0.d0
    do iz = 0, n_charge(is)
      p     = c11*cor_frac  (iz,i,j,is)   + c21*cor_frac  (iz,i+1,j,is) &
            + c12*cor_frac  (iz,i,j+1,is) + c22*cor_frac  (iz,i+1,j+1,is)
      dp_dT = c11*cor_frac_T(iz,i,j,is)   + c21*cor_frac_T(iz,i+1,j,is) &
            + c12*cor_frac_T(iz,i,j+1,is) + c22*cor_frac_T(iz,i+1,j+1,is)
      p_sum     = p_sum     + p
      E_ion     = E_ion     + p     * ion_energy(iz,is)
      dE_ion_dT = dE_ion_dT + dp_dT * ion_energy(iz,is)
      Z2        = Z2        + p     * real(iz,8)**2
      dZ2_dT    = dZ2_dT    + dp_dT * real(iz,8)**2
    end do
    E_ion     = E_ion     / p_sum
    dE_ion_dT = dE_ion_dT / p_sum
    Z2        = Z2        / p_sum
    dZ2_dT    = dZ2_dT    / p_sum

  end subroutine coronal_state



  !> Radiation function in JOREK units and its derivative with respect to T (Te with with_TiTe), equivalent to
  !! radiation_function_linear.
  pure subroutine radiation_rate(is, density, temperature, Lrad, dLrad_dT)
#ifdef USE_GPU
    !$omp declare target
#endif

    use constants,          only: MU_ZERO, EL_CHG, K_BOLTZ, ATOMIC_MASS_UNIT
    use mod_model_settings, only: with_TiTe
    use phys_module,        only: GAMMA, central_mass, central_density

    implicit none

    ! --- Routine parameters
    integer, intent(in)  :: is             !< Species
    real*8,  intent(in)  :: density        !< log10 density in m^-3
    real*8,  intent(in)  :: temperature    !< log10 electron temperature in K
    real*8,  intent(out) :: Lrad, dLrad_dT

    ! --- Local variables
    integer :: i, j, k, iz, i_rad
    integer :: ir(2), jr(2)
    real*8  :: wn, wt, c11, c21, c12, c22, p, dp_dT, p_sum
    real*8  :: v11(2), v21(2), v12(2), v22(2), g11(2), g21(2), g12(2), g22(2)
    real*8  :: rate, rate_sum, drate_sum, coef_rad

    ! --- Weights in the radiation coefficient tables: values (v) and temperature derivatives (g)
    do i_rad = 1, 2
      ir(i_rad)  = 1;     jr(i_rad)  = 1
      v11(i_rad) = 0.d0;  v21(i_rad) = 0.d0;  v12(i_rad) = 0.d0;  v22(i_rad) = 0.d0
      g11(i_rad) = 0.d0;  g21(i_rad) = 0.d0;  g12(i_rad) = 0.d0;  g22(i_rad) = 0.d0
      if (rad_n_dens(i_rad,is) == 0) cycle

      call locate(rad_n_dens(i_rad,is), rad_dens(:,i_rad,is), &
                  min(max(density, rad_dens(1,i_rad,is)), rad_dens(rad_n_dens(i_rad,is),i_rad,is)), i, wn)
      call locate(rad_n_temp(i_rad,is), rad_temp(:,i_rad,is), &
                  min(max(temperature, rad_temp(1,i_rad,is)), rad_temp(rad_n_temp(i_rad,is),i_rad,is)), j, wt)
      ir(i_rad)  = i
      jr(i_rad)  = j
      v11(i_rad) = (1.d0-wn) * (1.d0-wt)
      v21(i_rad) = wn        * (1.d0-wt)
      v12(i_rad) = (1.d0-wn) * wt
      v22(i_rad) = wn        * wt

      ! The derivative is zero outside of the temperature range and extrapolated in density, as in L2D2interp_grad
      if (temperature < rad_temp(1,i_rad,is) .or. temperature > rad_temp(rad_n_temp(i_rad,is),i_rad,is)) cycle
      wn = (density - rad_dens(i,i_rad,is)) / (rad_dens(i+1,i_rad,is) - rad_dens(i,i_rad,is))
      g12(i_rad) = (1.d0-wn) / (rad_temp(j+1,i_rad,is) - rad_temp(j,i_rad,is))
      g22(i_rad) = wn        / (rad_temp(j+1,i_rad,is) - rad_temp(j,i_rad,is))
      g11(i_rad) = -g12(i_rad)
      g21(i_rad) = -g22(i_rad)
    end do

    ! --- Coronal equilibrium
    call locate(cor_n_dens(is), cor_dens(:,is), &
                min(max(density, cor_dens(1,is)), cor_dens(cor_n_dens(is),is)), i, wn)
    call locate(cor_n_temp(is), cor_temp(:,is), &
                min(max(temperature, cor_temp(1,is)), cor_temp(cor_n_temp(is),is)), j, wt)
    c11 = (1.d0-wn) * (1.d0-wt)
    c21 = wn        * (1.d0-wt)
    c12 = (1.d0-wn) * wt
    c22 = wn        * wt

    Lrad = c11*cor_mean(4,i,j,is) + c21*cor_mean(4,i+1,j,is) + c12*cor_mean(4,i,j+1,is) + c22*cor_mean(4,i+1,j+1,is)
    Lrad = Lrad / 10.d0**density

    p_sum    = 0.d0
    dLrad_dT = 0.d0
    do iz = 0, n_charge(is)
      p     = c11*cor_frac  (iz,i,j,is)   + c21*cor_frac  (iz,i+1,j,is) &
            + c12*cor_frac  (iz,i,j+1,is) + c22*cor_frac  (iz,i+1,j+1,is)
      dp_dT = c11*cor_frac_T(iz,i,j,is)   + c21*cor_frac_T(iz,i+1,j,is) &
            + c12*cor_frac_T(iz,i,j+1,is) + c22*cor_frac_T(iz,i+1,j+1,is)
      p_sum = p_sum + p

      rate_sum  = 0.d0
      drate_sum = 0.d0
      do i_rad = 1, 2
        if (rad_n_dens(i_rad,is) == 0) cycle
        k = ir(i_rad)
        rate = 10.d0**( v11(i_rad)*rad_table(iz,k,  jr(i_rad),  i_rad,is) + v21(i_rad)*rad_table(iz,k+1,jr(i_rad),  i_rad,is) &
                      + v12(i_rad)*rad_table(iz,k,  jr(i_rad)+1,i_rad,is) + v22(i_rad)*rad_table(iz,k+1,jr(i_rad)+1,i_rad,is) )
        rate_sum  = rate_sum  + rate
        drate_sum = drate_sum + rate &
                  * ( g11(i_rad)*rad_table(iz,k,  jr(i_rad),  i_rad,is) + g21(i_rad)*rad_table(iz,k+1,jr(i_rad),  i_rad,is) &
                    + g12(i_rad)*rad_table(iz,k,  jr(i_rad)+1,i_rad,is) + g22(i_rad)*rad_table(iz,k+1,jr(i_rad)+1,i_rad,is) )
      end do
      dLrad_dT = dLrad_dT + dp_dT * rate_sum + p * drate_sum / 10.d0**temperature
    end do
    dLrad_dT = dLrad_dT / p_sum

    ! --- Convert from SI units (W.m^3) and 1/K to JOREK units
    coef_rad = (GAMMA-1.d0)*MU_ZERO**1.5d0*(central_mass*ATOMIC_MASS_UNIT)**0.5d0*(central_density*1.d20)**2.5d0
    Lrad     = Lrad     * coef_rad
    dLrad_dT = dLrad_dT * coef_rad * EL_CHG / K_BOLTZ / (EL_CHG*MU_ZERO*central_density*1.d20)
    if (.not. with_TiTe) dLrad_dT = dLrad_dT / 2.d0

    if (Lrad < 0.d0) then
      Lrad     = 0.d0
      dLrad_dT = 0.d0
    end if

  end subroutine radiation_rate



  !> Gas type of impurity i_imp (gas_D2, gas_Ar, gas_Ne or gas_other). Compares single characters of imp_type,
  !! because string comparison and trim are not available in device code.
  pure integer function gas_species(i_imp)
#ifdef USE_GPU
    !$omp declare target
#endif

    use phys_module, only: imp_type

    implicit none

    integer, intent(in) :: i_imp   !< Index in imp_type

    gas_species = gas_other
    if (i_imp < 1) return
    if (imp_type(i_imp)(3:3) /= ' ') return
    if (imp_type(i_imp)(1:1) == 'D' .and. imp_type(i_imp)(2:2) == '2') gas_species = gas_D2
    if (imp_type(i_imp)(1:1) == 'A' .and. imp_type(i_imp)(2:2) == 'r') gas_species = gas_Ar
    if (imp_type(i_imp)(1:1) == 'N' .and. imp_type(i_imp)(2:2) == 'e') gas_species = gas_Ne

  end function gas_species



  !> Mass of the main impurity. Unknown gases are treated as D2 (see the warning in init_imp_adas).
  pure subroutine main_impurity_mass(m_imp, m_i_over_m_imp)
#ifdef USE_GPU
    !$omp declare target
#endif

    use phys_module, only: central_mass, index_main_imp

    implicit none

    real*8, intent(out) :: m_imp            !< Mass number of the main impurity
    real*8, intent(out) :: m_i_over_m_imp   !< Mass ratio between main ions and the main impurity

    select case (gas_species(index_main_imp))
    case (gas_Ar)
      m_i_over_m_imp = central_mass/40. * (2.d0/2.01455279245d0) ! backwards compatibility
      m_imp          = 40.
    case (gas_Ne)
      m_i_over_m_imp = central_mass/20. * (2.d0/2.01455279245d0) ! backwards compatibility
      m_imp          = 20.
    case default
      m_i_over_m_imp = central_mass/2.
      m_imp          = 2.
    end select

  end subroutine main_impurity_mass

end module mod_impurity_tables
