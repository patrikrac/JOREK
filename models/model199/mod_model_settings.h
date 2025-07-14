/*
  Basic model-dependend hard-coded run parameters.
*/
#define jorek_model          199

#define hydrodynamics       .false.
#define reduced_MHD         .true.
#define full_MHD            .false.

#define with_TiTe           .false.
#define with_neutrals       .false.
#define with_impurities     .false.
#define with_Vpar           .false.
#define with_refluid        .false.

#define n_mod_ext            0

#define n_var                6

#define var_A3               0
#define var_AR               0
#define var_AZ               0
#define var_uR               0
#define var_uZ               0
#define var_up               0
#define var_rho              5
#define var_T                6
#define var_psi              1
#define var_u                2
#define var_zj               3 
#define var_w                4
#define var_Vpar             0
#define var_rhon             0
#define var_Ti               0
#define var_Te               0
#define var_jec              0
#define var_jec1             0
#define var_jec2             0
#define var_nre              0
#define var_rhoimp           0

/* element_matrix and element_matrix_fft combined into a single one? */
#define unified_element_matrix .false.