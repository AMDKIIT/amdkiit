MODULE yamlread
  CONTAINS
  SUBROUTINE kolafa_upcase(text)
    CHARACTER(LEN=*), INTENT(INOUT) :: text
    INTEGER :: i, code
    DO i = 1, LEN_TRIM(text)
      code = IACHAR(text(i:i))
      IF (code >= IACHAR('a') .AND. code <= IACHAR('z')) text(i:i) = ACHAR(code - 32)
    END DO
  END SUBROUTINE kolafa_upcase

  SUBROUTINE reading_input
  USE constants
  USE, INTRINSIC :: iso_fortran_env, ONLY:  output_unit
  USE yaml, ONLY: parse, error_length
  USE yaml_types, ONLY: type_node, type_dictionary, type_error,  &
                        type_list, type_list_item, type_scalar
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE kinds, ONLY: dp
  USE parallel_env, ONLY: debug, global_ncpu, ionode, n_cp_grps
  USE run_control, ONLY: coordinate_file, coordinate_unit, dav, davidson_fixed_pot_test, geo_opt, init, &
    input_filename, md, mts_timestep_factor, PATHOFINPUT, print_density, read_restart, restart_freq, &
    restart_freq_sc, restart_maxruntime, restart_nfiles, restart_read_slot, task_option, units, &
    total_charge, use_mts, wf_opt, write_restart, wfn_extrapolation, kolafa_k, kolafa_on, &
    bands, write_density, timing_level, timing_file, stress_output
  USE cell_opt_types, ONLY: cell_opt
  USE cell_types, ONLY: a_theta, cell_unit, cutoff, primitive_vec, symmetry_str, &
    use_user_mesh, user_mesh
  USE kpoint_types, ONLY: fold_to_bz, kpoints_present, kpt_from_list, kpt_mesh, &
    kpt_shift, kpt_time_reversal, nkpt, nq_mesh, qmesh, qmesh_coarse, qmesh_set, &
    wk, xkf_in
  USE electronic_state, ONLY: func_string, func_string_low, hfx_scale, hfx_scale_low, is_hybrid_func, &
    is_hybrid_func_low, open_shell, MULTIPLICITY, scale, scale_low, use_ace, ace_refresh_every
  USE ions_types, ONLY: atom_t, l_local, lmax, ppfile, skip, sp_t, tkb
  USE xc_f03_lib_m 
  USE mympi, ONLY: mympi_abort
  USE timers, ONLY: tm_set_level
  USE random, ONLY: set_random_seed
  USE kpath, ONLY: kpath_expand, kpath_label
  CLASS(type_node), POINTER :: root
  CHARACTER(LEN=error_length) :: error 
  CLASS(type_dictionary), POINTER :: dict,dict1
  CLASS (type_list), POINTER :: list
  CLASS (type_list_item), POINTER :: item, inner_item
  TYPE (type_error), POINTER :: io_err
    
  CHARACTER(LEN=:), ALLOCATABLE :: string,sms 
  INTEGER::is,i,nscale,seed_value,ik,nslot,nmesh
  CHARACTER(LEN=80)::id
  CHARACTER(LEN=2), ALLOCATABLE :: LABEL(:)  
  REAL(KIND=DP):: M_FACT
  REAL(KIND=DP) :: row4(4)
  LOGICAL :: saw_mesh, saw_list, saw_path
  REAL(KIND=DP), ALLOCATABLE :: path_vert(:, :)
  INTEGER, ALLOCATABLE :: path_step(:)
  INTEGER :: nvert
  LOGICAL :: mesh_ok
  INTEGER :: mesh_ios
  LOGICAL :: scale_hfx_given
  REAL(KIND=DP) :: libxc_hfx_default
  TYPE(xc_f03_func_t) :: xc_func
  TYPE(xc_f03_func_info_t) :: xc_info
  INTEGER :: func_id_check
  CHARACTER(LEN=20) :: restart_maxruntime_str  
  atom_t=0
  root => parse(trim(PATHOFINPUT)//input_filename,error = error)
  IF (error/='') then
    IF(IONODE)print*,trim(error)   
  END IF
  
  SELECT TYPE (root)
  CLASS is (type_dictionary)
  
       task_option = root%get_string('TASK',error=io_err)                          !TASK
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       IF (task_option.NE.'GEOMETRY_OPTIMIZATION' .AND. task_option.NE.'WAVEFUNCTION_OPTIMIZATION' &
        .AND. task_option.NE.'MOLECULAR_DYNAMICS' .AND. task_option.NE.'BANDS' &
        .AND. task_option.NE.'CELL_OPTIMIZATION')THEN
              IF(IONODE)write(6,*)"Invalid TASK !! Choose 'GEOMETRY_OPTIMIZATION' or 'WAVEFUNCTION_OPTIMIZATION' &
	      or 'MOLECULAR_DYNAMICS' or 'BANDS' or 'CELL_OPTIMIZATION'" 
       !IF (task_option.NE.'GEOMETRY_OPTIMIZATION' .AND. task_option.NE.'WAVEFUNCTION_OPTIMIZATION')THEN
       !IF(IONODE)write(6,*)"Invalid TASK !! Choose 'GEOMETRY_OPTIMIZATION' or 'WAVEFUNCTION_OPTIMIZATION'" 
              STOP
       ENDIF
       ! One integer seeds the uniform generator on every rank. Omitted means 1.
       seed_value = root%get_integer('RANDOM_SEED', 1, error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       ! Optional total charge in units of e. Omitted means neutral.
       total_charge = root%get_real('CHARGE', 0.0_dp, error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       CALL set_random_seed(seed_value)
       IF (ionode .AND. task_option=='MOLECULAR_DYNAMICS') &
            WRITE(6,'(A,I0)') 'RANDOM_SEED = ', seed_value
       !#dict => root%get_dictionary('UNITS',required=.TRUE.,error=io_err)           !UNITS
       !#IF (associated(io_err)) THEN 
       !  PRINT* ,trim(io_err%message)
       !  units%en="RYDBERG"
       !  units%coordi="BOHR"
       !ELSE 
       !  units%en = trim(dict%get_string("ENERGY","RYDBERG",error = io_err))
       !  IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       !  units%coordi = trim(dict%get_string("COORDINATES","BOHR",error = io_err))
       !  IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       !END IF 


       dict => root%get_dictionary('INITIALIZATION',required=.TRUE.,error=io_err)    !INITIALIZATION
       IF (associated(io_err)) THEN 
         IF(IONODE)PRINT* ,trim(io_err%message)
         init%wfunc="ATOMIC"
         init%hessian="UNIT"
         open_shell=.FALSE.
         multiplicity=1
       ELSE 
         init%wfunc = trim(dict%get_string("WAVEFUNCTION","ATOMIC",error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         !init%coordi = trim(dict%get_string("COORDINATES",error = io_err))
         !IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         init%hessian = trim(dict%get_string("HESSIAN","UNIT",error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         open_shell = (dict%get_logical("OPEN_SHELL",.FALSE.,error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         multiplicity = (dict%get_integer("MULTIPLICITY",1,error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       ENDIF
      
! Molecular dynamics
         IF(TASK_option=="MOLECULAR_DYNAMICS") THEN
           dict => root%get_dictionary('DYNAMICS',required=.TRUE.,error=io_err)       !MOLECULAR DYNAMICS
           IF (associated(io_err)) THEN 
                IF(IONODE)PRINT*,(trim(io_err%message))
                md%temperature=300.d0  ! in kelvin
                md%max_step=999
                md%time_step=1.0d0     ! in fs
                md%use_sinr = .FALSE.
           ELSE
                md%temperature = (dict%get_real("TEMPERATURE",error = io_err))
                IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
                md%max_step =  (dict%get_integer("MAX_STEPS",error = io_err))
                IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
                md%time_step = (dict%get_real("TIMESTEP",error = io_err))
                IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
                md%thermostat = (dict%get_string("THERMOSTAT",error = io_err))
                IF (associated(io_err))THEN
                  IF(IONODE)WRITE(*,*) "Temperature is not controlled"
                ELSE
                  SELECT CASE (trim(adjustl(md%thermostat)))
                      CASE ("SINR")
                          md%use_sinr = .TRUE.
                      CASE DEFAULT
                  IF(ionode)WRITE(*,*) "Invalid thermostat. See amdkiit_manual"
                  STOP
                  END SELECT
                ENDIF
                ! Optional. Absent or NONE keeps the previous converged orbitals.
                wfn_extrapolation = 'NONE'
                kolafa_k = 2
                kolafa_on = .FALSE.
                string = trim(dict%get_string("WFN_EXTRAPOLATION", "NONE", error=io_err))
                IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
                CALL kolafa_upcase(string)
                wfn_extrapolation = TRIM(string)
                kolafa_k = dict%get_integer("KOLAFA_K", 2, error=io_err)
                IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
                IF (TRIM(wfn_extrapolation) == 'NONE') THEN
                  kolafa_on = .FALSE.
                ELSE IF (TRIM(wfn_extrapolation) == 'KOLAFA') THEN
                  kolafa_on = .TRUE.
                  IF (kolafa_k < 0 .OR. kolafa_k > 4) THEN
                    IF (IONODE) WRITE(6, '(A,I0)') &
                         'KOLAFA_K must be between 0 and 4; got ', kolafa_k
                    STOP
                  END IF
                ELSE
                  IF (IONODE) WRITE(6, '(A,A)') &
                       'WFN_EXTRAPOLATION must be NONE or KOLAFA; got ', TRIM(wfn_extrapolation)
                  STOP
                END IF
           ENDIF

         ENDIF  
       
       dict => root%get_dictionary('OPTIMIZATION',required=.TRUE.,error=io_err)    !WAVEFUNCTION_OPTIMIZATION
       davidson_fixed_pot_test = .FALSE.
       ! Phase 5 defaults (Spec §6.5): absent keys leave the minimizer path unchanged.
       dav%solver = 'minimize'
       dav%ndim = 4
       dav%nbnd_extra = -1
       dav%it_max = 40
       dav%precond = 'safe'
       dav%diago_thr_init = 1.0e-2_dp
       dav%scf_max = 100
       dav%scf_tol = 1.0e-8_dp
       dav%mix_alpha = 0.3_dp
       dav%mix_nhist = 8
       dav%mix_kerker_q0 = 0.0_dp
       dav%mix_type = 'pulay'
       dav%nocc = 0
       IF (associated(io_err)) THEN 
         IF(IONODE)PRINT*,(trim(io_err%message))
         wf_opt%minimizer="CONJUGATE_GRADIENT"
         wf_opt%max_step=800
         wf_opt%g_cutoff=0.0000001d0
         IF(TASK_option=="GEOMETRY_OPTIMIZATION") THEN
         geo_opt%minimizer="LBFGS"
         geo_opt%max_step=100
         geo_opt%g_cutoff=0.0001d0
         ENDIF
         IF (TASK_option == "CELL_OPTIMIZATION") CALL read_cell_opt(dict, .FALSE.)
       ELSE
         dict1 => dict%get_dictionary('WAVEFUNCTION',required=.TRUE.,error=io_err)    
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         wf_opt%minimizer = trim(dict1%get_string("MINIMIZER","CONJUGATE_GRADIENT",error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         wf_opt%max_step = (dict1%get_integer("MAX_STEPS",800,error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         wf_opt%g_cutoff = (dict1%get_real("GRAD_CUTOFF",0.0000001d0,error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         ! Phase 4: optional fixed-potential Davidson validation (default false).
         davidson_fixed_pot_test = dict1%get_logical("DAVIDSON_FIXED_POT_TEST", .FALSE., error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         ! Phase 5: Davidson SCF keywords under the same WAVEFUNCTION block.
         dav%solver = trim(dict1%get_string("ELECTRONIC_SOLVER", "minimize", error=io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         CALL lowercase_inplace(dav%solver)
         dav%ndim = dict1%get_integer("DAVID_NDIM", 4, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%nbnd_extra = dict1%get_integer("NBND_EXTRA", -1, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%it_max = dict1%get_integer("DAVID_IT_MAX", 40, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%precond = trim(dict1%get_string("DAVID_PRECOND", "safe", error=io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         CALL lowercase_inplace(dav%precond)
         dav%diago_thr_init = dict1%get_real("DIAGO_THR_INIT", 1.0e-2_dp, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%scf_max = dict1%get_integer("SCF_MAX", 100, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%scf_tol = dict1%get_real("SCF_TOL", 1.0e-8_dp, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%mix_alpha = dict1%get_real("MIX_ALPHA", 0.3_dp, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%mix_nhist = dict1%get_integer("MIX_NHIST", 8, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%mix_kerker_q0 = dict1%get_real("MIX_KERKER_Q0", 0.0_dp, error=io_err)
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         dav%mix_type = trim(dict1%get_string("MIX_TYPE", "pulay", error=io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         CALL lowercase_inplace(dav%mix_type)
         IF (dav%solver /= 'minimize' .AND. dav%solver /= 'davidson') THEN
           IF (ionode) WRITE(6,*) 'ELECTRONIC_SOLVER must be minimize or davidson; got ', TRIM(dav%solver)
           STOP
         END IF
         IF (dav%ndim < 2 .OR. dav%ndim > 4) THEN
           IF (ionode) WRITE(6,*) 'DAVID_NDIM must be 2..4; got ', dav%ndim
           STOP
         END IF
         IF (dav%precond /= 'safe' .AND. dav%precond /= 'tpa') THEN
           IF (ionode) WRITE(6,*) 'DAVID_PRECOND must be safe or tpa; got ', TRIM(dav%precond)
           STOP
         END IF
         IF (dav%mix_type /= 'pulay' .AND. dav%mix_type /= 'linear') THEN
           IF (ionode) WRITE(6,*) 'MIX_TYPE must be pulay or linear; got ', TRIM(dav%mix_type)
           STOP
         END IF
         IF (davidson_fixed_pot_test .AND. dav%solver == 'davidson') THEN
           IF (ionode) WRITE(6,*) 'DAVIDSON_FIXED_POT_TEST and ELECTRONIC_SOLVER=davidson are mutually exclusive'
           STOP
         END IF
         IF(TASK_option=="GEOMETRY_OPTIMIZATION") THEN
         dict1 => dict%get_dictionary('GEOMETRY',required=.TRUE.,error=io_err)       !GEOMETRY OPTIMIZATION
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         geo_opt%minimizer = trim(dict1%get_string("MINIMIZER","BFGS",error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         geo_opt%max_step = (dict1%get_integer("MAX_STEPS",100,error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         geo_opt%g_cutoff = (dict1%get_real("GRAD_CUTOFF",0.001d0,error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         ENDIF
         IF (TASK_option == "CELL_OPTIMIZATION") CALL read_cell_opt(dict, .TRUE.)
       ENDIF

       symmetry_str = root%get_string('SYMMETRY',"CUBIC",error=io_err)                     !SYMMETRY
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       dict => root%get_dictionary('WAVEFUNCTION_CUTOFF',required=.TRUE.,error=io_err)  !WAVEFUNCTION CUTOFF
       IF (associated(io_err)) THEN
         IF(IONODE) PRINT*,trim(io_err%message)
         cutoff%pw= 80
         units%en="RYDBERG"
       ELSE
         cutoff%pw = (dict%get_real("VALUE",80.0d0,error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
         units%en = trim(dict%get_string("UNIT","RYDBERG",error = io_err))
         IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       END IF

      
       dict => root%get_dictionary('CELL',required=.TRUE.,error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       cell_unit = trim(dict%get_string("UNIT",error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       list => dict%get_list('DIMENSION',required=.TRUE.,error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

 
    item => list%first
    i=1
    DO WHILE(associated(item))
      SELECT TYPE (element => item%node)
      CLASS is (type_scalar)
        string =(element%string)
        READ(string,*)primitive_vec(i)
        item => item%next
      END SELECT
      i=i+1
    ENDDO
     !-------------------------------------------------------------
     list => dict%get_list('ANGLE',required=.TRUE.,error=io_err)
     IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))


      item => list%first
    i=1
    DO WHILE(associated(item))
      SELECT TYPE (element => item%node)
      CLASS is (type_scalar)
        string =(element%string)
        READ(string,*)a_theta(i)
        item => item%next
      END SELECT
      i=i+1
    ENDDO

  select case (trim(adjustl(cell_unit)))
  case ("ANGSTROM")
    primitive_vec = primitive_vec*angs2bohr
  case ("BOHR")
    primitive_vec = primitive_vec*1.0_dp
  case default
     if(ionode)write(*,*) "Invalid unit. See amdkiit_manual"
     stop
  end select


     !-------------------------------------------------------------
    dict => root%get_dictionary('INPUT',required=.TRUE.,error=io_err)
    IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      
     coordinate_file = trim(dict%get_string("COORDINATES_FILE",error = io_err))
     IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
     
     coordinate_unit = trim(dict%get_string("UNIT",error =io_err))
     IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

  select case (trim(adjustl(coordinate_unit)))
  case ("ANGSTROM")
     m_fact = angs2bohr 
  case ("BOHR")
     m_fact = 1.0_dp
  case default
     if(ionode)write(*,*) "Invalid unit. See amdkiit_manual"
     stop
  end select
    


     !sp_t = root%get_integer('NUMBER_OF_SPECIES',error=io_err)                          !TASK
     !IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
   call readcoordinate(coordinate_file,LABEL,m_fact)
!---------------------------------------------------------------------------------------
    ALLOCATE(PPFILE(sp_t),TKB(sp_t),LMAX(sp_t),SKIP(sp_t),l_local(sp_t))!ATOM_MASS(sp_t))!atom_p_sp(sp_t),ATOM_MASS(sp_t))
!-------------------------------------------------------------------------------------- 
  DO IS=1,sp_t
    write(id,*)is    
     dict1 => root%get_dictionary('SPECIES',required=.TRUE.,error=io_err)      !ATOMS
      
      dict => dict1%get_dictionary('LABEL'//trim(adjustl(id)),required=.TRUE.,error=io_err)      !ATOMS
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      

       string = trim(dict%get_string("ATOM",error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       if(string.ne.label(is)) then
        if(ionode)print*,"Species name different !!!!"
        STOP
       endif       
       ppfile(is)= trim(dict%get_string("PP_FILE",error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      
       string = trim(dict%get_string("PP_SCHEME",'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))     
           IF(INDEX(string,'KLEINMAN').NE.0)THEN
           tKB(Is)=.TRUE.
           ELSE
           tKB(Is)=.FALSE.
           ENDIF

        STRING =trim(dict%get_string("LMAX",error = io_err))
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      
        LMAX(IS)=LVAL(STRING)   

        !STRING = (dict%get_STRING("LOCAL",error = io_err))
        !IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
     
        L_LOCAL(IS)=LVAL(STRING)
 
        !atom_mass(is) = (dict%get_real("MASS",error = io_err))
        !IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      
        !atom_p_sp(is) = (dict%get_integer("NUMBER",error = io_err))
        !IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        !atom_t=atom_t+atom_p_sp(is)
  END DO


    dict => root%get_dictionary('OUTPUT',required=.TRUE.,error=io_err)         !OUTPUT
           IF (associated(io_err)) THEN
             IF(IONODE)PRINT*,(trim(io_err%message))
             debug=.FALSE.
             print_density=.FALSE.
           ELSE
            debug = (dict%get_logical("DEBUG",.FALSE.,error = io_err))
            IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

            print_density = (dict%get_logical("PRINT_DENSITY",.FALSE.,error = io_err))
            IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

            write_density = dict%get_logical("WRITE_DENSITY", .FALSE., error=io_err)
            IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
            stress_output = dict%get_logical("STRESS", .FALSE., error=io_err)
            IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
            IF (write_density .AND. task_option /= 'WAVEFUNCTION_OPTIMIZATION') THEN
              IF (ionode) WRITE(6, '(A)') 'OUTPUT: WRITE_DENSITY needs TASK: WAVEFUNCTION_OPTIMIZATION'
              STOP 1
            END IF
          endif

    ! BANDS: settings of TASK: BANDS. Every key has a default.
    IF (task_option == 'BANDS') THEN
      nullify(io_err)
      dict => root%get_dictionary('BANDS', required=.FALSE., error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (associated(dict)) THEN
        bands%density_file = trim(dict%get_string('DENSITY_FILE', './DENSITY.dat', error=io_err))
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        bands%nbnd = dict%get_integer('NBND', -1, error=io_err)
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        bands%diago_thr = dict%get_real('DIAGO_THR', 1.0e-8_dp, error=io_err)
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        IF (bands%nbnd == 0 .OR. bands%nbnd < -1 .OR. bands%diago_thr <= 0.0_dp) THEN
          IF (ionode) WRITE(6, '(A)') 'BANDS: NBND and DIAGO_THR must be positive'
          STOP 1
        END IF
        bands%dos = dict%get_logical('DOS', .FALSE., error=io_err)
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        bands%pdos = dict%get_logical('PDOS', .FALSE., error=io_err)
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        bands%dos_sigma = dict%get_real('DOS_SIGMA', 0.1_dp, error=io_err)
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        IF (bands%pdos) bands%dos = .TRUE.
        IF (bands%dos_sigma < 0.001_dp) THEN
          IF (ionode) WRITE(6, '(A)') 'BANDS: DOS_SIGMA must be at least 0.001 eV'
          STOP 1
        END IF
      END IF
    END IF


!//===========================================================================================
!//  RESTART  (write-side only, for now)
!//===========================================================================================
    dict => root%get_dictionary('RESTART',required=.TRUE.,error=io_err)        !RESTART
    IF (associated(io_err)) THEN
      IF(IONODE)PRINT*,(trim(io_err%message))
      write_restart      = .FALSE.
      restart_freq       = 0
      restart_freq_sc    = 0
      restart_nfiles     = 1
      restart_maxruntime = 0.0d0
      read_restart        = .FALSE.   
      restart_read_slot   = 1         
        IF (IONODE) THEN
        IF (debug) WRITE(*,*) "DEBUG: RESTART block not found -- using defaults"
        IF (debug) WRITE(*,*) "DEBUG: RESTART WRITE       = ", write_restart
        IF (debug) WRITE(*,*) "DEBUG: RESTART STORE       = ", restart_freq
        IF (debug) WRITE(*,*) "DEBUG: RESTART STORE_SC    = ", restart_freq_sc
        IF (debug) WRITE(*,*) "DEBUG: RESTART MAXRUNTIME  = ", restart_maxruntime, " sec"
      ENDIF
    ELSE
      write_restart = (dict%get_logical("WRITE",.FALSE.,error = io_err))
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

      restart_freq = (dict%get_integer("STORE",0,error = io_err))
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

      restart_freq_sc = (dict%get_integer("STORE_SC",0,error = io_err))
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      restart_nfiles = (dict%get_integer("RESTFILE",1,error = io_err))
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
     
      read_restart = (dict%get_logical("READ",.FALSE.,error = io_err))          ! NEW
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))            ! NEW

      restart_read_slot = (dict%get_integer("READ_SLOT",1,error = io_err))      ! NEW
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))            ! NEW
    
 
      IF (restart_nfiles < 0) THEN
        IF(IONODE) WRITE(*,*) "ERROR: RESTFILE must be >= 0."
        STOP
      ENDIF



      restart_maxruntime_str = trim(dict%get_string("MAXRUNTIME","00:00:00",error = io_err))
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      restart_maxruntime = parse_hhmmss(restart_maxruntime_str)

      IF (IONODE) THEN
        IF (debug) WRITE(*,*) "DEBUG: RESTART WRITE       = ", write_restart
        IF (debug) WRITE(*,*) "DEBUG: RESTART STORE       = ", restart_freq
        IF (debug) WRITE(*,*) "DEBUG: RESTART STORE_SC    = ", restart_freq_sc
        IF (debug) WRITE(*,*) "DEBUG: RESTART RESTFILE    = ", restart_nfiles
        IF (debug) WRITE(*,*) "DEBUG: RESTART MAXRUNTIME  = ", restart_maxruntime_str, &
                    " (", restart_maxruntime, " sec)"
        IF (debug) WRITE(*,*) "DEBUG: RESTART READ         = ", read_restart
        IF (debug) WRITE(*,*) "DEBUG: RESTART READ_SLOT    = ", restart_read_slot

                IF (restart_freq==0) THEN
          WRITE(*,*) "INFO: STORE=0 -> restart written effectively only at end of run."
        ELSE
          WRITE(*,*) "INFO: restart written every ", restart_freq, " step(s)."
        ENDIF
        IF (restart_maxruntime <= 0.0d0) THEN
          WRITE(*,*) "INFO: MAXRUNTIME disabled -> no walltime-triggered checkpoint."
        ELSE
          WRITE(*,*) "INFO: walltime-triggered checkpoint at ", restart_maxruntime, " sec."
        ENDIF

     
        IF (write_restart) THEN
          IF (TASK_OPTION.EQ.'GEOMETRY_OPTIMIZATION' .OR. &
               TASK_OPTION.EQ.'CELL_OPTIMIZATION') THEN
            CALL EXECUTE_COMMAND_LINE('mkdir -p ./RESTART_GEO')
            IF (debug) WRITE(*,*) "DEBUG: RESTART_GEO directory ensured (mkdir -p)."
          ELSE
            CALL EXECUTE_COMMAND_LINE('mkdir -p ./RESTART_WF')
            IF (debug) WRITE(*,*) "DEBUG: RESTART_WF directory ensured (mkdir -p)."
          ENDIF
        ENDIF 
       
      ENDIF
    ENDIF
!//===========================================================================================

!//===========================================================================================
!//  PARALLEL (CP-GROUPS, Step A)
!//===========================================================================================
    dict => root%get_dictionary('PARALLEL',required=.TRUE.,error=io_err)        !PARALLEL
    IF (associated(io_err)) THEN
      IF(IONODE)PRINT*,(trim(io_err%message))
      n_cp_grps = 1
      IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: PARALLEL block not found -- CP_GROUPS = 1 (default)"
    ELSE
      n_cp_grps = dict%get_integer("MPI_GROUPS",1,error = io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: CP_GROUPS = ", n_cp_grps
    ENDIF
!//===========================================================================================

IF (MOD(global_ncpu, n_cp_grps) /= 0) THEN
  IF (IONODE) THEN
    WRITE(6,'(A,I0,A,I0,A)') 'ERROR: CP_GROUPS (',n_cp_grps, &
         ') must evenly divide the number of MPI ranks (',global_ncpu,')'
    FLUSH(6)
  ENDIF
  CALL mympi_abort('MPI_GROUPS must evenly divide the number of MPI ranks')
ENDIF
!//===========================================================================================      
    dict => root%get_dictionary('DFT',required=.TRUE.,error=io_err)                 !!DFT
    IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

    use_mts = dict%get_logical("USE_MTS", .FALSE., error=io_err)
    IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
    
    !-----------------------------------------------------------------
    ! USE_ACE: independent of USE_MTS. Valid standalone (ACE-alone),
    ! under MTS (MTACE, restricted to the LOW level by md_driver's
    ! status_ace toggling), or absent (plain HFX / MTS-alone).
    !-----------------------------------------------------------------
    use_ace = dict%get_logical("USE_ACE", .FALSE., error=io_err)
    IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

    ! ACE_REFRESH = 0 (default) rebuilds the projector only at SCF step 1.
    ! N > 0 rebuilds every N steps, then once after convergence, and the
    ! SCF continues until it converges again on that fresh projector.
    ace_refresh_every = dict%get_integer("ACE_REFRESH", 0, error=io_err)
    IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
    IF (ace_refresh_every < 0) THEN
      IF (IONODE) WRITE(*,*) "ERROR: ACE_REFRESH must be >= 0. Value = ", ace_refresh_every
      STOP
    END IF
    ! With ACE_REFRESH = 0 the projector stays that of the starting orbitals. The
    ! energy is then not stationary and the forces and the stress are wrong.
    IF (use_ace .AND. ace_refresh_every == 0 .AND. &
        (task_option == 'CELL_OPTIMIZATION' .OR. stress_output)) THEN
      ace_refresh_every = 5      ! 10 and more can make the SCF diverge
      IF (IONODE) WRITE(6, '(A)') 'NOTE: the stress needs a refreshed ACE projector. ACE_REFRESH is set to 5.'
    END IF

    IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: USE_ACE = ", use_ace
    IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: ACE_REFRESH = ", ace_refresh_every


    IF (use_mts) THEN

       mts_timestep_factor = dict%get_integer("TIMESTEP_FACTOR", 1, error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       !--------------------------------------------------------------
       ! HIGH_FUNC -> func_string(1:3)   [reuses existing HIGH-level vars]
       !--------------------------------------------------------------
       dict1 => dict%get_dictionary('HIGH_FUNC',required=.TRUE.,error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       func_string(1) = trim(dict1%get_string("EXCHANGE",   'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       func_string(2) = trim(dict1%get_string("CORRELATION",'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       func_string(3) = trim(dict1%get_string("XC",         'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       !--------------------------------------------------------------
       ! LOW_FUNC -> func_string_low(1:3)   [new, independent]
       !--------------------------------------------------------------
       dict1 => dict%get_dictionary('LOW_FUNC',required=.TRUE.,error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       func_string_low(1) = trim(dict1%get_string("EXCHANGE",   'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       func_string_low(2) = trim(dict1%get_string("CORRELATION",'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       func_string_low(3) = trim(dict1%get_string("XC",         'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       IF(IONODE) THEN
          IF (debug) WRITE(*,*) "DEBUG: USE_MTS = ", use_mts
          IF (debug) WRITE(*,*) "DEBUG: TIMESTEP_FACTOR = ", mts_timestep_factor
          IF (debug) WRITE(*,*) "DEBUG: HIGH_FUNC func_string(1:3) = ", &
                      trim(func_string(1))," | ",trim(func_string(2))," | ",trim(func_string(3))
          IF (debug) WRITE(*,*) "DEBUG: LOW_FUNC  func_string_low(1:3) = ", &
                      trim(func_string_low(1))," | ",trim(func_string_low(2))," | ",trim(func_string_low(3))
       ENDIF

    ELSE
       !--------------------------------------------------------------
       ! Original non-MTS path — unchanged
       !--------------------------------------------------------------
       func_string(1)= trim(dict%get_string("EXCHANGE",'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       func_string(2) = trim(dict%get_string("CORRELATION",'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
       func_string(3) = trim(dict%get_string("XC",'NONE',error = io_err))
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

    ENDIF
!//==============================================================================================
! Read DFT section
!dict => root%get_dictionary('DFT',required=.TRUE.,error=io_err)
!IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

! Functionals
!func_string(1) = trim(dict%get_string("EXCHANGE",'NONE',error = io_err))
!IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

!func_string(2) = trim(dict%get_string("CORRELATION",'NONE',error = io_err))
!IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

!func_string(3) = trim(dict%get_string("XC",'NONE',error = io_err))
!IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

!--------------------------------------------------------------------
! Read SCALE values: SCALE(1) for EXCHANGE, SCALE(2) for CORRELATION,
! SCALE(3) for XC. Defaults: 1.0 where functional is present,
! 0.0 otherwise.
!--------------------------------------------------------------------
!--------------------------------------------------------------------
! Read component scale factors
!--------------------------------------------------------------------
scale(:) = 0.0_dp

scale(1) = dict%get_real("SCALE_EXCHANGE", 1.0_dp, error=io_err)
IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

scale(2) = dict%get_real("SCALE_CORRELATION", 1.0_dp, error=io_err)
IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

scale(3) = dict%get_real("SCALE_XC", 1.0_dp, error=io_err)
IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

DO nscale = 1,3
  IF (scale(nscale) < 0.0_dp .OR. scale(nscale) > 1.0_dp) THEN
    IF(IONODE) WRITE(*,*) "ERROR: SCALE value out of range [0,1] for index ", nscale, &
                ". Value = ", scale(nscale)
    STOP
  ENDIF
END DO

!--------------------------------------------------------------------
! Read SCALE_HFX. Read WITHOUT a default first, purely to detect
! whether the user actually supplied the keyword — this lets us
! enforce presence/absence rules based on is_hybrid_func.
!--------------------------------------------------------------------
hfx_scale = dict%get_real("SCALE_HFX", error=io_err)
scale_hfx_given = .NOT. associated(io_err)
IF (.NOT. scale_hfx_given) hfx_scale = 0.0_dp   ! placeholder; fixed below
!--------------------------------------------------------------------
! Determine whether the chosen functional is a hybrid (i.e. carries
! its own exact-exchange fraction), by querying libxc directly —
! not by string-matching functional names.
!--------------------------------------------------------------------
is_hybrid_func     = .FALSE.
libxc_hfx_default  = 0.0_dp

DO nscale = 1,3
  IF (trim(func_string(nscale)) /= 'NONE') THEN
    func_id_check = xc_f03_functional_get_number(trim(func_string(nscale)))
    IF (func_id_check < 0) THEN
      IF(IONODE) WRITE(*,*) "ERROR: Unrecognized libxc functional name: ", &
                              trim(func_string(nscale))
      STOP
    ENDIF
    CALL xc_f03_func_init(xc_func, func_id_check, XC_UNPOLARIZED)
    xc_info = xc_f03_func_get_info(xc_func)
    CALL check_xc_family(func_string(nscale), xc_f03_func_info_get_family(xc_info))
    SELECT CASE(xc_f03_func_info_get_family(xc_info))
    CASE(XC_FAMILY_HYB_GGA, XC_FAMILY_HYB_MGGA)
      is_hybrid_func    = .TRUE.
      libxc_hfx_default = MAX(libxc_hfx_default, xc_f03_hyb_exx_coef(xc_func))
    END SELECT
    CALL xc_f03_func_end(xc_func)
  ENDIF
END DO

!--------------------------------------------------------------------
! Enforce SCALE_HFX presence/value rules based on hybrid status
!--------------------------------------------------------------------
IF (.NOT. is_hybrid_func) THEN
  IF (scale_hfx_given .AND. hfx_scale /= 0.0_dp) THEN
    IF(IONODE) THEN
      WRITE(*,*) "ERROR: SCALE_HFX was given, but the requested functional has &
                  &no exact-exchange (Hartree-Fock) component."
      WRITE(*,*) "       EXCHANGE='"   //trim(func_string(1))// &
                  "'  CORRELATION='"   //trim(func_string(2))// &
                  "'  XC='"            //trim(func_string(3))//"'"
      WRITE(*,*) "       Remove SCALE_HFX, or choose a HYB_GGA_XC_* / HYB_MGGA_XC_* &
                  &libxc functional."
    ENDIF
    STOP
  ENDIF
  hfx_scale = 0.0_dp

ELSE
  IF (scale_hfx_given) THEN
    IF (hfx_scale < 0.0_dp .OR. hfx_scale > 1.0_dp) THEN
      IF(IONODE) WRITE(*,*) "ERROR: SCALE_HFX must be in [0,1]. Value = ", hfx_scale
      STOP
    ENDIF
  ELSE
    IF (libxc_hfx_default <= 0.0_dp) THEN
      IF(IONODE) THEN
        WRITE(*,*) "ERROR: Functional is hybrid but libxc reported no default &
                    &exact-exchange fraction, and SCALE_HFX was not given."
        WRITE(*,*) "       Please supply SCALE_HFX explicitly for this functional."
      ENDIF
      STOP
    ENDIF
    hfx_scale = libxc_hfx_default
    IF(IONODE) WRITE(*,*) "SCALE_HFX not given: using libxc's default exact-exchange &
                            &fraction = ", hfx_scale
  ENDIF
ENDIF
IF(IONODE) THEN
  IF (debug) WRITE(*,*) "DEBUG: func_string(1:3) = ", trim(func_string(1)), " | ", &
              trim(func_string(2)), " | ", trim(func_string(3))
  IF (debug) WRITE(*,*) "DEBUG: is_hybrid_func    = ", is_hybrid_func
  IF (debug) WRITE(*,*) "DEBUG: libxc_hfx_default = ", libxc_hfx_default
  IF (debug) WRITE(*,*) "DEBUG: hfx_scale (as read, unvalidated) = ", hfx_scale
ENDIF

IF (use_mts) THEN
   is_hybrid_func_low    = .FALSE.
   hfx_scale_low         = 0.0_dp

   DO nscale = 1,3
     IF (trim(func_string_low(nscale)) /= 'NONE') THEN
       func_id_check = xc_f03_functional_get_number(trim(func_string_low(nscale)))
       IF (func_id_check < 0) THEN
         IF(IONODE) WRITE(*,*) "ERROR: Unrecognized libxc functional name (LOW_FUNC): ", &
                                 trim(func_string_low(nscale))
         STOP
       ENDIF
       CALL xc_f03_func_init(xc_func, func_id_check, XC_UNPOLARIZED)
       xc_info = xc_f03_func_get_info(xc_func)
       CALL check_xc_family(func_string_low(nscale), xc_f03_func_info_get_family(xc_info))
       SELECT CASE(xc_f03_func_info_get_family(xc_info))
       CASE(XC_FAMILY_HYB_GGA, XC_FAMILY_HYB_MGGA)
         is_hybrid_func_low = .TRUE.
         hfx_scale_low      = MAX(hfx_scale_low, xc_f03_hyb_exx_coef(xc_func))
       END SELECT
       CALL xc_f03_func_end(xc_func)
     ENDIF
   END DO
!+++++++++++++++++++++++++
       !--------------------------------------------------------------
       ! LOW_FUNC component scale factors (mirrors scale(1:3) for HIGH)
       !--------------------------------------------------------------
       scale_low(:) = 0.0_dp

       scale_low(1) = dict1%get_real("SCALE_EXCHANGE", 1.0_dp, error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       scale_low(2) = dict1%get_real("SCALE_CORRELATION", 1.0_dp, error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       scale_low(3) = dict1%get_real("SCALE_XC", 1.0_dp, error=io_err)
       IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))

       DO nscale = 1,3
         IF (scale_low(nscale) < 0.0_dp .OR. scale_low(nscale) > 1.0_dp) THEN
           IF(IONODE) WRITE(*,*) "ERROR: SCALE value out of range [0,1] for LOW_FUNC index ", nscale, &
                       ". Value = ", scale_low(nscale)
           STOP
         ENDIF
       END DO
!+++++++++++++++++++++++++

   IF(IONODE) THEN
      IF (debug) WRITE(*,*) "DEBUG: LOW_FUNC scale_low(1:3) = ", scale_low(1), " | ", scale_low(2), " | ", scale_low(3)
      IF (debug) WRITE(*,*) "DEBUG: LOW_FUNC is_hybrid_func_low = ", is_hybrid_func_low
      IF (debug) WRITE(*,*) "DEBUG: LOW_FUNC hfx_scale_low       = ", hfx_scale_low
   ENDIF
ENDIF





 
    ! K1 / D7. An absent KPOINTS block leaves kpoints_present false.
    kpoints_present = .FALSE.
    fold_to_bz = .TRUE.
    kpt_from_list = .FALSE.
    kpt_time_reversal = .FALSE.
    qmesh_set = .FALSE.
    qmesh_coarse = .FALSE.
    qmesh = 0
    nq_mesh = 0
    kpt_mesh = 0
    kpt_shift = 0
    nkpt = 0
    nullify(io_err)
    dict => root%get_dictionary('KPOINTS', required=.FALSE., error=io_err)
    IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
    IF (associated(dict)) THEN
      kpoints_present = .TRUE.
      string = dict%get_string('FOLD_TO_BZ', 'TRUE', error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      SELECT CASE (trim(adjustl(string)))
      CASE ('TRUE', 'true', 'T', '.TRUE.')
        fold_to_bz = .TRUE.
      CASE ('FALSE', 'false', 'F', '.FALSE.')
        fold_to_bz = .FALSE.
      CASE DEFAULT
        IF (ionode) WRITE(6, '(A)') 'KPOINTS: FOLD_TO_BZ must be TRUE or FALSE'
        STOP
      END SELECT
      string = dict%get_string('TIME_REVERSAL', 'FALSE', error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      SELECT CASE (trim(adjustl(string)))
      CASE ('TRUE', 'true', 'T', '.TRUE.')
        kpt_time_reversal = .TRUE.
      CASE ('FALSE', 'false', 'F', '.FALSE.')
        kpt_time_reversal = .FALSE.
      CASE DEFAULT
        IF (ionode) WRITE(6, '(A)') 'KPOINTS: TIME_REVERSAL must be TRUE or FALSE'
        STOP
      END SELECT
      string = dict%get_string('UNIT', 'CRYSTAL', error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (trim(adjustl(string)) /= 'CRYSTAL') THEN
        IF (ionode) WRITE(6, '(A)') 'KPOINTS: UNIT must be CRYSTAL'
        STOP
      END IF

      saw_mesh = .FALSE.
      saw_list = .FALSE.
      nullify(io_err)
      list => dict%get_list('MESH', required=.FALSE., error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (associated(list)) THEN
        saw_mesh = .TRUE.
        item => list%first
        nmesh = 0
        DO WHILE (associated(item))
          nmesh = nmesh + 1
          IF (nmesh <= 3) THEN
            SELECT TYPE (element => item%node)
            CLASS IS (type_scalar)
              string = element%string
              READ(string, *) kpt_mesh(nmesh)
            CLASS DEFAULT
              IF (ionode) WRITE(6, '(A)') 'KPOINTS: MESH entries must be integers'
              STOP
            END SELECT
          END IF
          item => item%next
        END DO
        IF (nmesh /= 3) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: MESH must have 3 positive integers'
          STOP
        END IF
        IF (ANY(kpt_mesh < 1)) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: MESH must have 3 positive integers'
          STOP
        END IF
      END IF

      nullify(io_err)
      list => dict%get_list('SHIFT', required=.FALSE., error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (associated(list)) THEN
        IF (.NOT. saw_mesh) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: SHIFT requires MESH'
          STOP
        END IF
        item => list%first
        nmesh = 0
        DO WHILE (associated(item))
          nmesh = nmesh + 1
          IF (nmesh <= 3) THEN
            SELECT TYPE (element => item%node)
            CLASS IS (type_scalar)
              string = element%string
              READ(string, *) kpt_shift(nmesh)
            CLASS DEFAULT
              IF (ionode) WRITE(6, '(A)') 'KPOINTS: SHIFT entries must be 0 or 1'
              STOP
            END SELECT
          END IF
          item => item%next
        END DO
        IF (nmesh /= 3 .OR. ANY(kpt_shift /= 0 .AND. kpt_shift /= 1)) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: SHIFT must be three values, each 0 or 1'
          STOP
        END IF
      END IF

      nullify(io_err)
      list => dict%get_list('LIST', required=.FALSE., error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (associated(list)) THEN
        saw_list = .TRUE.
        item => list%first
        nkpt = 0
        DO WHILE (associated(item))
          nkpt = nkpt + 1
          item => item%next
        END DO
        IF (nkpt < 1) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: LIST is empty'
          STOP
        END IF
        ALLOCATE(xkf_in(3, nkpt), wk(nkpt))
        item => list%first
        ik = 0
        DO WHILE (associated(item))
          ik = ik + 1
          SELECT TYPE (element => item%node)
          CLASS IS (type_list)
            inner_item => element%first
          CLASS DEFAULT
            IF (ionode) WRITE(6, '(A)') 'KPOINTS: each LIST row needs 4 numbers'
            STOP
          END SELECT
          nslot = 0
          DO WHILE (associated(inner_item))
            nslot = nslot + 1
            IF (nslot <= 4) THEN
              SELECT TYPE (element => inner_item%node)
              CLASS IS (type_scalar)
                string = element%string
                READ(string, *) row4(nslot)
              CLASS DEFAULT
                IF (ionode) WRITE(6, '(A)') 'KPOINTS: each LIST row needs 4 numbers'
                STOP
              END SELECT
            END IF
            inner_item => inner_item%next
          END DO
          IF (nslot /= 4) THEN
            IF (ionode) WRITE(6, '(A)') 'KPOINTS: each LIST row needs 4 numbers'
            STOP
          END IF
          xkf_in(1:3, ik) = row4(1:3)
          wk(ik) = row4(4)
          item => item%next
        END DO
        kpt_from_list = .TRUE.
      END IF

      ! PATH: rows [k1, k2, k3, N], TASK: BANDS only. N is the number of
      ! intervals to the next row, 0 for a break. Optional LABELS, one per row.
      saw_path = .FALSE.
      nullify(io_err)
      list => dict%get_list('PATH', required=.FALSE., error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (associated(list)) THEN
        saw_path = .TRUE.
        IF (task_option /= 'BANDS') THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: PATH needs TASK: BANDS'
          STOP 1
        END IF
        IF (saw_mesh .OR. saw_list) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: give only one of MESH, LIST and PATH'
          STOP 1
        END IF
        nvert = 0
        item => list%first
        DO WHILE (associated(item))
          nvert = nvert + 1
          item => item%next
        END DO
        ALLOCATE(path_vert(3, nvert), path_step(nvert))
        mesh_ok = nvert >= 1
        ik = 0
        item => list%first
        DO WHILE (associated(item))
          ik = ik + 1
          nslot = 0
          row4 = 0.0_dp
          SELECT TYPE (element => item%node)
          CLASS IS (type_list)
            inner_item => element%first
          CLASS DEFAULT
            nullify(inner_item)
          END SELECT
          DO WHILE (associated(inner_item))
            nslot = nslot + 1
            IF (nslot <= 4) THEN
              SELECT TYPE (element => inner_item%node)
              CLASS IS (type_scalar)
                string = element%string
                READ(string, *, IOSTAT=mesh_ios) row4(nslot)
                IF (mesh_ios /= 0) mesh_ok = .FALSE.
              CLASS DEFAULT
                mesh_ok = .FALSE.
              END SELECT
            END IF
            inner_item => inner_item%next
          END DO
          IF (nslot /= 4 .OR. row4(4) < 0.0_dp .OR. row4(4) /= ANINT(row4(4))) mesh_ok = .FALSE.
          path_vert(:, ik) = row4(1:3)
          path_step(ik) = NINT(row4(4))
          item => item%next
        END DO
        IF (.NOT. mesh_ok) THEN
          IF (ionode) WRITE(6, '(A)') &
               'KPOINTS: each PATH row needs 3 coordinates and a number of intervals >= 0'
          STOP 1
        END IF
        CALL kpath_expand(nvert, path_vert, path_step)
        ALLOCATE(kpath_label(nvert))
        kpath_label = ''
        nullify(io_err)
        list => dict%get_list('LABELS', required=.FALSE., error=io_err)
        IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
        IF (associated(list)) THEN
          ik = 0
          item => list%first
          DO WHILE (associated(item))
            ik = ik + 1
            SELECT TYPE (element => item%node)
            CLASS IS (type_scalar)
              IF (ik <= nvert) kpath_label(ik) = TRIM(ADJUSTL(element%string))
            END SELECT
            item => item%next
          END DO
          IF (ik /= nvert) THEN
            IF (ionode) WRITE(6, '(A)') 'KPOINTS: LABELS needs one label for each PATH row'
            STOP 1
          END IF
        END IF
        DEALLOCATE(path_vert, path_step)
      END IF

      IF (saw_mesh .AND. saw_list) THEN
        IF (ionode) WRITE(6, '(A)') 'KPOINTS: give MESH or LIST, not both'
        STOP
      END IF
      IF (.NOT. saw_mesh .AND. .NOT. saw_list .AND. .NOT. saw_path) THEN
        IF (ionode) WRITE(6, '(A)') 'KPOINTS: MESH or LIST is required'
        STOP
      END IF
      IF (kpt_time_reversal .AND. kpt_from_list) THEN
        IF (ionode) WRITE(6, '(A)') 'KPOINTS: TIME_REVERSAL is MESH only'
        STOP
      END IF

      ! QMESH: [n1, n2, n3], inside KPOINTS, optional. Absent keeps the k mesh
      ! as the exchange mesh (Appendix B). A LIST has no such mesh.
      nullify(io_err)
      list => dict%get_list('QMESH', required=.FALSE., error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (associated(list)) THEN
        IF (.NOT. saw_mesh) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: QMESH is MESH only'
          STOP
        END IF
        item => list%first
        nmesh = 0
        DO WHILE (associated(item))
          nmesh = nmesh + 1
          IF (nmesh <= 3) THEN
            SELECT TYPE (element => item%node)
            CLASS IS (type_scalar)
              string = element%string
              READ(string, *) qmesh(nmesh)
            CLASS DEFAULT
              IF (ionode) WRITE(6, '(A)') 'KPOINTS: QMESH must have 3 positive integers'
              STOP
            END SELECT
          END IF
          item => item%next
        END DO
        IF (nmesh /= 3 .OR. ANY(qmesh < 1)) THEN
          IF (ionode) WRITE(6, '(A)') 'KPOINTS: QMESH must have 3 positive integers'
          STOP
        END IF
        qmesh_set = .TRUE.
      END IF
    END IF

    ! FFT_MESH: [n1, n2, n3], top level, optional. The real-space FFT mesh
    ! used in place of the default from the density cutoff (init_module.f90
    ! reads use_user_mesh and user_mesh). An absent key changes nothing.
    nullify(io_err)
    list => root%get_list('FFT_MESH', required=.FALSE., error=io_err)
    IF (associated(io_err)) THEN
      IF (ionode) WRITE(6, '(A)') 'FFT_MESH must have 3 positive integers'
      STOP
    END IF
    IF (associated(list)) THEN
      item => list%first
      nmesh = 0
      mesh_ok = .TRUE.
      DO WHILE (associated(item))
        nmesh = nmesh + 1
        IF (nmesh <= 3) THEN
          SELECT TYPE (element => item%node)
          CLASS IS (type_scalar)
            string = element%string
            READ(string, *, IOSTAT=mesh_ios) user_mesh(nmesh)
            IF (mesh_ios /= 0) mesh_ok = .FALSE.
          CLASS DEFAULT
            mesh_ok = .FALSE.
          END SELECT
        END IF
        item => item%next
      END DO
      IF (nmesh /= 3 .OR. .NOT. mesh_ok) THEN
        IF (ionode) WRITE(6, '(A)') 'FFT_MESH must have 3 positive integers'
        STOP
      END IF
      IF (ANY(user_mesh < 1)) THEN
        IF (ionode) WRITE(6, '(A)') 'FFT_MESH must have 3 positive integers'
        STOP
      END IF
      use_user_mesh = .TRUE.
    END IF


!//===========================================================================================
!//  TIMING  (timing report; every key has a default)
!//===========================================================================================
    nullify(io_err)
    dict => root%get_dictionary('TIMING', required=.FALSE., error=io_err)
    IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
    IF (associated(dict)) THEN
      timing_level = dict%get_integer('LEVEL', 1, error=io_err)
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
      IF (timing_level < 0 .OR. timing_level > 3) THEN
        IF (ionode) WRITE(6, '(A)') 'TIMING: LEVEL must be 0, 1, 2 or 3'
        STOP 1
      END IF
      timing_file = trim(dict%get_string('FILE', '', error=io_err))
      IF (associated(io_err)) CALL CHECK_ERROR(trim(io_err%message))
    END IF
    CALL tm_set_level(timing_level)
!//===========================================================================================

  END SELECT !!end 

  CALL root%finalize()
  DEALLOCATE(root)
  

  DO Is=1,sp_t
    SKIP(Is)=-1
    IF(TKB(IS).AND.L_LOCAL(IS).GE.0.AND.L_LOCAL(IS).LE.LMAX(IS))THEN
    L_LOCAL(IS)=L_LOCAL(IS)+1
    ELSE
    L_LOCAL(IS)=LMAX(IS)+1
    ENDIF

    IF(TKB(IS).AND.SKIP(IS).GE.0.AND.SKIP(IS).LE.LMAX(IS))THEN
    SKIP(IS)=SKIP(IS)+1
    ELSE
    SKIP(IS)=LMAX(IS)+2
    ENDIF
    LMAX(IS)=LMAX(IS)+1
  ENDDO



END SUBROUTINE reading_input

!//===========================================================================================
!//  NEW: HH:MM:SS -> seconds, for RESTART%MAXRUNTIME
!//===========================================================================================
FUNCTION parse_hhmmss(str) RESULT(total_sec)
  USE kinds
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: ionode
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: str
  REAL(KIND=DP) :: total_sec
  CHARACTER(LEN=20) :: s
  INTEGER :: hh, mm, ss, i1, i2, ios

  s = trim(adjustl(str))
  hh = 0 ; mm = 0 ; ss = 0

  i1 = INDEX(s,':')
  IF (i1 == 0) THEN
    IF(IONODE)WRITE(*,*) "Invalid MAXRUNTIME format. Use HH:MM:SS."
    STOP
  ENDIF
  i2 = INDEX(s(i1+1:),':')
  IF (i2 == 0) THEN
    IF(IONODE)WRITE(*,*) "Invalid MAXRUNTIME format. Use HH:MM:SS."
    STOP
  ENDIF
  i2 = i1 + i2

  READ(s(1:i1-1),   *, IOSTAT=ios) hh
  IF (ios /= 0) THEN
    IF(IONODE)WRITE(*,*) "Invalid MAXRUNTIME format. Use HH:MM:SS."
    STOP
  ENDIF
  READ(s(i1+1:i2-1),*, IOSTAT=ios) mm
  IF (ios /= 0) THEN
    IF(IONODE)WRITE(*,*) "Invalid MAXRUNTIME format. Use HH:MM:SS."
    STOP
  ENDIF
  READ(s(i2+1:),    *, IOSTAT=ios) ss
  IF (ios /= 0) THEN
    IF(IONODE)WRITE(*,*) "Invalid MAXRUNTIME format. Use HH:MM:SS."
    STOP
  ENDIF

  total_sec = DBLE(hh)*3600.0d0 + DBLE(mm)*60.0d0 + DBLE(ss)
END FUNCTION parse_hhmmss



SUBROUTINE lowercase_inplace(s)
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(INOUT) :: s
  INTEGER :: i, c
  DO i = 1, LEN_TRIM(s)
    c = ICHAR(s(i:i))
    IF (c >= ICHAR('A') .AND. c <= ICHAR('Z')) s(i:i) = CHAR(c + 32)
  END DO
END SUBROUTINE lowercase_inplace

! Stops unless cal_vpot_ex (xc.f90) evaluates this LibXC family. The list must
! match the SELECT CASE blocks there.
SUBROUTINE check_xc_family(name, family)
  USE parallel_env, ONLY: ionode
  USE xc_f03_lib_m, ONLY: XC_FAMILY_LDA, XC_FAMILY_GGA, XC_FAMILY_HYB_GGA
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: name
  INTEGER, INTENT(IN) :: family

  SELECT CASE (family)
  CASE (XC_FAMILY_LDA, XC_FAMILY_GGA, XC_FAMILY_HYB_GGA)
    RETURN
  END SELECT
  IF (ionode) THEN
    WRITE(6, '(3A)') 'ERROR: functional ', TRIM(name), ' is not supported.'
    WRITE(6, '(A)') '       Only LDA_*, GGA_* and HYB_GGA_* functionals of LibXC are available.'
    FLUSH(6)
  END IF
  STOP 1
END SUBROUTINE check_xc_family

SUBROUTINE CHECK_ERROR(msg)
  USE yaml
  USE yaml_types
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: ionode
IMPLICIT NONE
CHARACTER(LEN=*)              :: msg
IF(IONODE)PRINT* ,msg
STOP 1
END SUBROUTINE



FUNCTION LVAL(L)
 IMPLICIT NONE
 CHARACTER,INTENT(IN)::L
 INTEGER  :: LVAL

 IF(L.EQ.'S')THEN
 LVAL=0
 ELSE IF(L.EQ.'P')THEN
 LVAL=1
 ELSE IF(L.EQ.'D')THEN
 LVAL=2
 ELSE IF(L.EQ.'F')THEN
 LVAL=3
 ELSE IF(L.EQ.'G')THEN
 LVAL=4
 ELSE IF(L.EQ.'H')THEN
 LVAL=5
 ELSE
 LVAL=-1
 ENDIF
END FUNCTION



   SUBROUTINE readcoordinate(filename,LABEL,fact_m)
   ! Phase 4: pull symbols from domain modules (was system_data_types facade).
   USE kinds, ONLY: dp
   USE run_control, ONLY: PATHOFINPUT
   USE max_parameter_pp, ONLY: spmax
   USE parallel_env, ONLY: ionode
   USE ions_types, ONLY: atco, atom_p_sp, atom_t, na_max, sp_t

   IMPLICIT NONE
   CHARACTER(LEN=*),intent(IN)               :: filename
   CHARACTER(LEN=*),ALLOCATABLE, intent(OUT)              :: LABEL(:)
   REAL(KIND=DP),INTENT(IN)::fact_m
   INTEGER                                   :: J,I,IA,numLines,iunit
   CHARACTER LINE*80, PATH*42

    character(len=2) :: current_element, previous_element
    integer :: num_elements,count
    logical :: first_element
    character(len=2), allocatable :: elements(:)
    integer, allocatable :: scr_counts(:)

   ALLOCATE(scr_counts(spmax))
   !ALLOCATE(LABEL(SP_T))
    previous_element="  "
    atom_t = 0
    sp_t=0
    scr_counts=1

    OPEN(UNIT=11,FILE=trim(PATHOFINPUT)//filename, ACTION = "READ" ,STATUS='OLD' )
    read(11,*,iostat=i) 
    read(11,*,iostat=i)
 
    DO
        read(11,*,iostat=i) current_element
        if (i /= 0) exit ! Exit loop when end of file is reached
        if(current_element.ne.previous_element)then
        sp_t=sp_t+1
        IF (sp_t > spmax) THEN
          IF (ionode) WRITE(6, '(A,I0,A)') 'ERROR: more than ', spmax, &
               ' species in the coordinate file. List the atoms of one species together.'
          STOP 1
        END IF
        else 
        scr_counts(sp_t)= scr_counts(sp_t) +1
        endif
        previous_element=current_element
        atom_t = atom_t + 1
    END DO
   CLOSE(11)
   
    ALLOCATE(atom_p_sp(sp_t))
    DO I=1,sp_t
    atom_p_sp(I)=scr_counts(I)  
    ENDDO

    DEALLOCATE(scr_counts)

   DO I=1,sp_t
    NA_MAX=MAX(atom_p_sp(I),NA_MAX)
   ENDDO

  
   ALLOCATE(ATCO(3,NA_MAX,sp_t))
   ALLOCATE(LABEL(SP_T))

   OPEN(UNIT=12,FILE=trim(PATHOFINPUT)//filename, ACTION = "READ" , STATUS='OLD' )
   READ(12,*)
   READ(12,*)
   DO J=1,sp_t
     DO IA=1,atom_p_sp(J)
     READ(12,*)LABEL(J),(ATCO(I,IA,J),I=1,3)
     !K=K+1
     ENDDO
   ENDDO
   ATCO=ATCO*Fact_m
   CLOSE(12)
 END SUBROUTINE readcoordinate
 
 SUBROUTINE read_and_print
 ! Phase 4: pull symbols from domain modules (was system_data_types facade).
 USE run_control, ONLY: input_filename, PATHOFINPUT
 IMPLICIT NONE 
 INTEGER IOS
 CHARACTER(LEN=100) :: line ! declare a character variable to store each line of text
   write(6,"(A)") repeat("*", 93)
   write(6, "(3A)")repeat(" ", 40),"INPUT DETAILS",repeat(" ", 40)
   write(6,"(A)") repeat("*", 93)
   open(10, file=trim(PATHOFINPUT)//input_filename, status='old', action='read') ! open the input file for reading
   do 
     read(10, '(A)', iostat=ios) line ! read a line of text from the file and check the status
     if (ios < 0) exit ! if end of file is reached, exit the loop
     if (ios > 0) stop 'Error reading file' ! if an error occurs, stop the program
     write(*, '(A)') line ! write the line of text to the standard output
   end do 
   close(unit=10) ! close the input file
   write(6,"(A)") repeat("*", 93)
 END SUBROUTINE read_and_print

  ! OPTIMIZATION: CELL. present = .FALSE. when the OPTIMIZATION block is absent.
  SUBROUTINE read_cell_opt(opt_dict, have_opt)
    USE kinds, ONLY: dp
    USE yaml_types, ONLY: type_dictionary, type_error
    USE cell_opt_types, ONLY: cell_opt
    USE parallel_env, ONLY: ionode
    TYPE(type_dictionary), POINTER :: opt_dict
    LOGICAL, INTENT(IN) :: have_opt
    TYPE(type_dictionary), POINTER :: cell_dict
    TYPE(type_error), POINTER :: io_err
    CHARACTER(LEN=16) :: dof

    IF (.NOT. have_opt) RETURN
    NULLIFY(io_err)
    cell_dict => opt_dict%get_dictionary('CELL', required=.FALSE., error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    IF (.NOT. ASSOCIATED(cell_dict)) RETURN

    dof = TRIM(cell_dict%get_string('CELL_DOF', 'ALL', error=io_err))
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    CALL kolafa_upcase(dof)
    IF (TRIM(dof) /= 'ALL' .AND. TRIM(dof) /= 'VOLUME' .AND. &
         TRIM(dof) /= 'SHAPE' .AND. TRIM(dof) /= 'AXES') THEN
      IF (ionode) WRITE(6, '(A,A)') 'CELL_DOF must be ALL, VOLUME, SHAPE or AXES; got ', TRIM(dof)
      STOP
    END IF
    cell_opt%dof = dof
    cell_opt%pressure = cell_dict%get_real('PRESSURE', 0.0_dp, error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    cell_opt%max_step = cell_dict%get_integer('MAX_STEPS', 100, error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    cell_opt%g_cutoff = cell_dict%get_real('FORCE_CUTOFF', 3.0e-4_dp, error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    cell_opt%stress_cutoff = cell_dict%get_real('STRESS_CUTOFF', 0.05_dp, error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    cell_opt%max_basis = cell_dict%get_integer('MAX_BASIS', 5, error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    cell_opt%pulay_correction = cell_dict%get_logical('PULAY_CORRECTION', .FALSE., error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    cell_opt%weight = cell_dict%get_real('WEIGHT', 2.0_dp, error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
    IF (cell_opt%weight <= 0.0_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'WEIGHT must be positive'
      STOP
    END IF
    cell_opt%max_displacement = cell_dict%get_real('MAX_DISPLACEMENT', 0.3_dp, error=io_err)
    IF (ASSOCIATED(io_err)) CALL CHECK_ERROR(TRIM(io_err%message))
  END SUBROUTINE read_cell_opt

END MODULE yamlread


