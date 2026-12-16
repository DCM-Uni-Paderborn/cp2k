!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM spectral_localizer_extended_unittest
   USE cp_log_handling,                        ONLY: cp_add_default_logger,&
                                                     cp_logger_create,&
                                                     cp_logger_release,&
                                                     cp_logger_type,&
                                                     cp_rm_default_logger
   USE machine,                                ONLY: default_output_unit
   USE message_passing,                        ONLY: mp_para_env_type,&
                                                     mp_world_finalize,&
                                                     mp_world_init
   USE spectral_localizer_extended_test_cases, ONLY: check_localizer_2d,&
                                                     check_localizer_3d,&
                                                     check_localizer_flattening

   IMPLICIT NONE
   TYPE(mp_para_env_type), POINTER :: para_env
   TYPE(cp_logger_type), POINTER :: logger
   INTEGER :: io

   ALLOCATE (para_env)
   CALL mp_world_init(para_env)
   io = -1
   IF (para_env%is_source()) io = default_output_unit
   CALL cp_logger_create(logger, para_env=para_env, default_global_unit_nr=io, close_global_unit_on_dealloc=.FALSE.)
   CALL cp_add_default_logger(logger)
   CALL check_localizer_2d()
   CALL check_localizer_3d()
   CALL check_localizer_flattening(para_env)
   CALL cp_rm_default_logger()
   CALL cp_logger_release(logger)
   DEALLOCATE (para_env)
   CALL mp_world_finalize()
END PROGRAM spectral_localizer_extended_unittest
