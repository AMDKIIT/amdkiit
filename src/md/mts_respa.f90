MODULE mts_respa_module
  USE kinds, ONLY: dp
  USE parallel_env, ONLY: ionode
  USE electronic_state, ONLY: func_string, scale, hfx_scale, is_hybrid_func, func_string_low, &
       scale_low, hfx_scale_low, is_hybrid_func_low
  IMPLICIT NONE

  ! "active" high-level values, saved so LOW can overwrite the working
  ! set and HIGH can be restored without re-reading yaml
  CHARACTER(LEN=80) :: func_string_high_saved(3)
  REAL(KIND=dp)     :: scale_high_saved(3)
  REAL(KIND=dp)     :: hfx_scale_high_saved
  LOGICAL           :: is_hybrid_func_high_saved

  LOGICAL, SAVE :: mts_levels_saved = .FALSE.

CONTAINS

  SUBROUTINE set_mts_level(level)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: level

    ! Save the HIGH-level values once, on first call, before they get
    ! overwritten by a LOW switch -- func_string/scale/hfx_scale/is_hybrid_func
    ! are populated with HIGH's values by yamlread.f90 when use_mts=.TRUE.
    IF (.NOT. mts_levels_saved) THEN
       func_string_high_saved   = func_string
       scale_high_saved         = scale
       hfx_scale_high_saved     = hfx_scale
       is_hybrid_func_high_saved= is_hybrid_func
       mts_levels_saved = .TRUE.
    ENDIF

    SELECT CASE (TRIM(level))
    CASE ('HIGH')
       func_string    = func_string_high_saved
       scale          = scale_high_saved
       hfx_scale      = hfx_scale_high_saved
       is_hybrid_func = is_hybrid_func_high_saved
    CASE ('LOW')
       func_string    = func_string_low
       scale          = scale_low
       hfx_scale      = hfx_scale_low
       is_hybrid_func = is_hybrid_func_low
    CASE DEFAULT
       IF (ionode) WRITE(*,*) 'ERROR set_mts_level: invalid level, use HIGH or LOW: ', TRIM(level)
       STOP
    END SELECT
     IF(IONODE) WRITE(*,*) "MTS: running level=", level
  END SUBROUTINE set_mts_level

END MODULE mts_respa_module
