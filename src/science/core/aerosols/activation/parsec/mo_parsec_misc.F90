! *****************************COPYRIGHT*******************************
!
! (c) [University of Exeter] [2025]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
! *****************************COPYRIGHT*******************************
!
!  Description: PARSEC MODULE: A collection is miscellaneous subroutines
!                              Here we have a collection of miscellaneous
!                              subroutines which do not belong in any other
!                              module.
!
!  PARSEC Model Original: IMAU Cloud Parcel Model (2009).
!    Developed by G.J. Roelofs, IMAU, Utrecht University, November 2009
!  Updated to PARSEC (2023):
!    Daniel Partridge, University of Exeter
!    Paul Bowen, University of Exeter
!    Jamie Knight, University of Exeter
!  PARSEC code can be found: https://github.com/UoE-ACC/parsec
!  PARSEC-UKCA branch can be found: https://github.com/UoE-ACC/parsec-ukca
!
!  UKCA is a community model supported by The Met Office and
!  NCAS, with components provided by The University of Cambridge,
!  University of Leeds, University of Oxford and The Met Office.
!  See www.ukca.ac.uk
!
! Code Owners: D. G. Partridge (UoE), P. Bowen (UoE), J. Knight (UoE)
! Funding acknowledgements: NERC CLOSURE Grant, Reference : NE/W001713/1
!
! This file belongs in section: UKCA
!
!  Code Description:
!    Language:  FORTRAN 90
!
! ######################################################################
!
! Subroutine Interface:
! ----------------------------------------------------------------------
MODULE mo_parsec_misc

  USE mo_parsec_iostreams,        ONLY: chantmp, std_out
  USE mo_parsec_kind,             ONLY: wp

  IMPLICIT NONE

  INTEGER, PUBLIC :: linelength

  !-------------------------------------
  ! Declare SUBROUTINEs PUBLIC/PRIVATE
  PUBLIC :: is_OS_linux, bool2int, titleline, horizontalline, set_linelen, &
            halfhorizontalline, bannermessage, &
            file_length, initial_splash, balloonsplash, cloud_base_splash, &
            cloud_top_splash, parcel_rising_splash, parcel_falling_splash, &
            writing_model_diags_message, real2str, int2str, is_ascending, &
            display_tracker_message, error_message, warning_message, &
            print_elapsed_time, cube_root
  ! PRIVATE ::


  !-----------------------------------------------------------------------------
  CONTAINS
  !-----------------------------------------------------------------------------


  !-----------------------------------------------------------------------------
  !> Function to perform a cube root
  REAL(wp) PURE FUNCTION cube_root(x)
    REAL(wp), INTENT(IN) :: x
    cube_root = x**(1.0_wp/3.0_wp)
  END FUNCTION cube_root


  !-----------------------------------------------------------------------------
  !> A simple function to print the elapsed time to the console.
  IMPURE SUBROUTINE print_elapsed_time(start_time, current_time)
    REAL(wp), INTENT(IN) :: start_time
    REAL(wp), INTENT(IN) :: current_time
    REAL(wp) :: elapsed_time
    elapsed_time = current_time - start_time
    WRITE(std_out,FMT='(a,f8.2,a)') 'Elapsed time: ', elapsed_time, ' seconds'
    RETURN
  END SUBROUTINE print_elapsed_time

  !-----------------------------------------------------------------------------
  !> A little wrapper to print a banner message to console
  IMPURE SUBROUTINE bannermessage(message)
    CHARACTER(len=*), INTENT(IN) :: message
    WRITE(std_out,FMT='(a)') " "
    WRITE(std_out,FMT='(a)') horizontalline()
    WRITE(std_out,FMT='(a)') titleline(message)
    WRITE(std_out,FMT='(a)') horizontalline()
    RETURN
  END SUBROUTINE bannermessage

  !-----------------------------------------------------------------------------
  !> Displays a consistent error message, with the exit flag, module name
  !> routine name and message.
  IMPURE SUBROUTINE error_message(flag, module_name, routine_name, message)
    INTEGER, INTENT(IN) :: flag
    CHARACTER(len=*), INTENT(IN) :: module_name
    CHARACTER(len=*), INTENT(IN) :: routine_name
    CHARACTER(len=*), INTENT(IN) :: message

    IF (flag /= 0) THEN
      WRITE(std_out,FMT='(a)') titleline("?????","~")
      WRITE(std_out,FMT='(a)') titleline(" ERROR ","?")
      WRITE(std_out,FMT='(a,I7)') 'Error flag   : ', flag
      WRITE(std_out,FMT='(a,a)')  'Module name : ', TRIM(module_name)
      WRITE(std_out,FMT='(a,a)')  'Routine name : ', TRIM(routine_name)
      WRITE(std_out,FMT='(a,a)')  'Error message: ', TRIM(message)
      WRITE(std_out,FMT='(a)') titleline(" ERROR ","!")
      WRITE(std_out,FMT='(a)') titleline("?????","~")
      CALL EXIT(status=flag) !exit program. Success flag status=0
    END IF

    RETURN
  END SUBROUTINE error_message

  !-----------------------------------------------------------------------------
  !> Displays a consistent warning message, with the warning flag, module name
  !> routine name and message.
  IMPURE SUBROUTINE warning_message(flag, module_name, routine_name, message)
    INTEGER, INTENT(IN) :: flag
    CHARACTER(len=*), INTENT(IN) :: module_name
    CHARACTER(len=*), INTENT(IN) :: routine_name
    CHARACTER(len=*), INTENT(IN) :: message

    IF (flag /= 0) THEN
      WRITE(std_out,FMT='(a)') titleline("?????","~")
      WRITE(std_out,FMT='(a)') titleline(" WARNING ","?")
      WRITE(std_out,FMT='(a,I7)') 'Error flag   : ', flag
      WRITE(std_out,FMT='(a,a)')  'Module name : ', TRIM(module_name)
      WRITE(std_out,FMT='(a,a)')  'Routine name : ', TRIM(routine_name)
      WRITE(std_out,FMT='(a,a)')  'Error message: ', TRIM(message)
      WRITE(std_out,FMT='(a)') titleline(" WARNING ","?")
      WRITE(std_out,FMT='(a)') titleline("?????","~")
    END IF

    RETURN
  END SUBROUTINE warning_message


  !-----------------------------------------------------------------------------
  !> Sets the line length for the display output.
  PURE ELEMENTAL SUBROUTINE set_linelen(num_aerosols, linelen)
    INTEGER, INTENT(IN) :: num_aerosols
    INTEGER, INTENT(OUT) :: linelen

    linelen = 86 + (num_aerosols-1)*11

    RETURN
  END SUBROUTINE set_linelen


  !-----------------------------------------------------------------------------
  !> Wrapper for writing a message to screen when writing diagnostics
  IMPURE SUBROUTINE writing_model_diags_message(height, height_above_cloud_base)
    REAL(wp), INTENT(IN) :: height
    REAL(wp), INTENT(IN), OPTIONAL :: height_above_cloud_base
    IF (PRESENT(height_above_cloud_base)) THEN
      WRITE(std_out,FMT='(a,f8.1,a,f6.1,a)') 'Writing diagnostics at: ', height, &
      'm above surface, ', height_above_cloud_base, 'm above cloud base. '
    ELSE
      WRITE(std_out,FMT='(a,f6.1,a)') 'Writing diagnostics at: ', height, 'm above surface. '
    END IF
    RETURN
  END SUBROUTINE writing_model_diags_message


  !-----------------------------------------------------------------------------
  !> Wrapper for writing a message to screen
  IMPURE SUBROUTINE display_tracker_message(time, height, updraft, ssat)
    REAL(wp), INTENT(IN) :: time
    REAL(wp), INTENT(IN) :: height
    REAL(wp), INTENT(IN) :: updraft
    REAL(wp), INTENT(IN) :: ssat
    WRITE(std_out,FMT='(a,f11.1, a,f9.2, a,f5.2, a,f8.4, a)') &
      "Time:", time, "s, ", height, "m above surface, velocity=", updraft, "m/s, ssat=", ssat*100.0_wp , "%"
    RETURN
  END SUBROUTINE display_tracker_message


  !-----------------------------------------------------------------------------
  !> Displays an initial model splash message to screen.
  IMPURE SUBROUTINE initial_splash
    WRITE(std_out,FMT='(a)') " "
    WRITE(std_out,FMT='(a)') titleline(".__________________________________________________________________.")
    WRITE(std_out,FMT='(a)') titleline("|                                                                  |")
    WRITE(std_out,FMT='(a)') titleline("|   ____     ___     _____    ____    ____    ___         ,~-.     |")
    WRITE(std_out,FMT='(a)') titleline("|  (  _ \   / _ \   (  _  \  / ___)  (  __)  / __)      _( (  ).   |")
    WRITE(std_out,FMT='(a)') titleline("|   ) __/  /  .  \   )    /  \___ \   ) _)  ( (__      ( `(  '  )  |")
    WRITE(std_out,FMT='(a)') titleline("|  (__)    \_/ \_/  (__)\_)  (____/  (____)  \___)      `--=~~~'   |")
    WRITE(std_out,FMT='(a)') titleline("|                                                                  |")
    WRITE(std_out,FMT='(a)') titleline("|  Pseudo-Adiabatic bin-micRophySics university of Exeter          |")
    WRITE(std_out,FMT='(a)') titleline("|  Cloud parcel model                                              |")
    WRITE(std_out,FMT='(a)') titleline("|                                                                  |")
    WRITE(std_out,FMT='(a)') titleline("|  Version 7.xx                                                    |")
    WRITE(std_out,FMT='(a)') titleline("|  G. Roelofs, Utrecht University (ICPM)                           |")
    WRITE(std_out,FMT='(a)') titleline("|  D. Partridge, University of Exeter (PARSEC)                     |")
    WRITE(std_out,FMT='(a)') titleline("|  P. Bowen, University of Exeter (PARSEC)                         |")
    WRITE(std_out,FMT='(a)') titleline("|__________________________________________________________________|")
    WRITE(std_out,FMT='(a)') " "

    RETURN
  END SUBROUTINE initial_splash


  !-----------------------------------------------------------------------------
  !> Displays an air baloon and clouds to screen.
  IMPURE SUBROUTINE balloonsplash
    WRITE(std_out,FMT='(a)') titleline("                                                                        ")
    WRITE(std_out,FMT='(a)') titleline("       ,~-.                   ,~-.                                      ")
    WRITE(std_out,FMT='(a)') titleline("     _( (  ).               ,(  ' )-.         ,~'`-.                    ")
    WRITE(std_out,FMT='(a)') titleline("    ( `(  '  )           ,~' `  ' )  )      _(   _) )                   ")
    WRITE(std_out,FMT='(a)') titleline("     `--=~~~'           ( ( .--.===.--.    (  `    ' )                  ")
    WRITE(std_out,FMT='(a)') titleline("                         `.%%.;::|888.#`.   `-'`~~=~'`                  ")
    WRITE(std_out,FMT='(a)') titleline("                         /%%/::::|8888\##\                   ,~~`-.     ")
    WRITE(std_out,FMT='(a)') titleline("         ,~`~-.         |%%/:::::|88888\##|                _(   )  )    ")
    WRITE(std_out,FMT='(a)') titleline("       (   )   ).       |%%|:::::|88888|##|.,-.           ( `( '  )     ")
    WRITE(std_out,FMT='(a)') titleline("      (  '    `  )      \%%|:::::|88888|##/    )_          `~~==-'      ")
    WRITE(std_out,FMT='(a)') titleline("       `-~~'`=~'`        \%\:::::|88888/#/ ( `'  )                      ")
    WRITE(std_out,FMT='(a)') titleline("                          \%\::::|8888/#/(  ,  -'`-.                    ")
    WRITE(std_out,FMT='(a)') titleline("                      ,~-. `%\:::|888/#'(  (     ') )        ,~--~.     ")
    WRITE(std_out,FMT='(a)') titleline("                     (  ) )_ `\__|__/'   `~-~=--~~='       _( `'   )    ")
    WRITE(std_out,FMT='(a)') titleline("                    ( ` ')  ) [VVVVV]                     (  '  )_  )   ")
    WRITE(std_out,FMT='(a)') titleline("                   (_(_.~~~'   \|_|/                     (  `     ') )  ")
    WRITE(std_out,FMT='(a)') titleline("                               [XXX]                      `-~==~,~~-'   ")
    WRITE(std_out,FMT='(a)') titleline("                                """"""                                     ") !have to offset this line)
    WRITE(std_out,FMT='(a)') titleline("                                                                        ")

    RETURN
  END SUBROUTINE balloonsplash


  !-----------------------------------------------------------------------------
  !> Displays a message for cloud base.
  IMPURE SUBROUTINE cloud_base_splash(height)
    REAL(wp), INTENT(IN) :: height

    CHARACTER(len=16) :: string

    ! do printing
    WRITE(std_out,FMT='(a)') titleline("              ,--.  ,~~`-.         ,~--~.               ,-~'=-. ,~'`~-.         ")
    WRITE(std_out,FMT='(a)') titleline("       ,~-. ,( , )_(   )  ),~~'-,_( `'   ) _,~=,_,~`~-.'    ) _(    _) ),       ")
    WRITE(std_out,FMT='(a)') titleline("     _( (  ).  ` ( `( '  )  (  `(  '  )_  )    (   )   ).    (  `      ' )      ")
    WRITE(std_out,FMT='(a)') titleline("    ( `(  '  )  (  ,~~==-'`-,~'(  `     ') )  (  '    `  ),'`~-'`~,=,~'``       ")
    WRITE(std_out,FMT='(a)') titleline("     `--=~~~'`--~='`            `-~==~,~~-' `' `-~~'`=~'`       /////           ")

    WRITE(string,FMT='(f16.2)') height
    WRITE(std_out,FMT='(a)') titleline(TRIM("cloud base at " // TRIM(ADJUSTL(string))//'m'),'~')

    RETURN
  END SUBROUTINE cloud_base_splash


  !-----------------------------------------------------------------------------
  !> Displays a message for cloud top.
  IMPURE SUBROUTINE cloud_top_splash(height)
    REAL(wp), INTENT(IN) :: height

    CHARACTER(len=16) :: string

    ! do printing
    WRITE(std_out,FMT='(a)') titleline("          ,--.  ,~~`-.         ,~--~.               ,-~'=-. ,~'`~-.     ")
    WRITE(std_out,FMT='(a)') titleline("   ,~-. ,( , )_(   )  ),~~'-,_( `'   ) _,~=,_,~`~-.'    ) _(    _) ),   ")
    WRITE(std_out,FMT='(a)') titleline(" _( (  ).  ` ( `( '  )  (  `(  '  )_  )    (   )   ).    (  `      ' )  ")
    WRITE(std_out,FMT='(a)') titleline("( `(  '  )  (  ,~~==-'`-,~'(  `     ') )  (  '    `  ),'`~-'`~,=,~'``   ")
    WRITE(std_out,FMT='(a)') titleline(" `--=~~~'`--~='`            `-~==~,~~-' `' `-~~'`=~'`       /////       ")

    WRITE(string,FMT='(f16.2)') height
    WRITE(std_out,FMT='(a)') titleline(TRIM("cloud top at " // TRIM(ADJUSTL(string))//'m'),'~')

    RETURN
  END SUBROUTINE cloud_top_splash


  !-----------------------------------------------------------------------------
  !> Displays a message for the parcel beginning to rise.
  IMPURE SUBROUTINE parcel_rising_splash(vcycles_complete)
    INTEGER, OPTIONAL, INTENT(IN) :: vcycles_complete

    CHARACTER(len=2) :: vcycles_string

    WRITE(vcycles_string,FMT='(I2)') vcycles_complete

    IF (PRESENT(vcycles_complete)) THEN
      WRITE(std_out,FMT='(a)') titleline("p a r c e l  r i s i n g","~")
      WRITE(std_out,FMT='(a)') titleline(TRIM(ADJUSTL(vcycles_string)) // "  " // "v - c y c l e s  c o m p l e t e","~")
    ELSE
      WRITE(std_out,FMT='(a)') titleline("p a r c e l  r i s i n g","~")
    END IF

    RETURN
  END SUBROUTINE parcel_rising_splash

  !-----------------------------------------------------------------------------
  !> Displays a message for the parcel beginning to fall.
  IMPURE SUBROUTINE parcel_falling_splash
    WRITE(std_out,FMT='(a)') titleline("     `       ")
    WRITE(std_out,FMT='(a)') titleline("   ` \\`     ")
    WRITE(std_out,FMT='(a)') titleline("  ` \`,--.   ")
    WRITE(std_out,FMT='(a)') titleline("    `(    )  ")
    WRITE(std_out,FMT='(a)') titleline("      `--'   ")
    WRITE(std_out,FMT='(a)') titleline("p a r c e l  f a l l i n g","~")
    RETURN
  END SUBROUTINE parcel_falling_splash


  !-----------------------------------------------------------------------------
  !> Returns the number of lines in a file. If file is empty, returns 0.
  IMPURE INTEGER FUNCTION file_length(file_name)
    CHARACTER(len=*), INTENT(IN) :: file_name

    INTEGER :: count

    OPEN (unit=chantmp, file=file_name, status='old')
    count=0
    DO
      READ (chantmp,*,END=110)
      count=count+1
    END DO
    110 CONTINUE
    CLOSE (chantmp) ! must close

    file_length=count

    RETURN
  END FUNCTION file_length


  !-----------------------------------------------------------------------------
  !> Perform a little trick to work out whether we are using windows or a
  !! linux based system.
  IMPURE LOGICAL FUNCTION is_OS_linux()

    CHARACTER(len=1000) :: cwd
    CHARACTER(len=1) :: dir_firstchar

    CALL getcwd(cwd)
    ! write (*,"(a)") trim(cwd)
    dir_firstchar = cwd !intentional truncation

    IF (dir_firstchar.eq.'/') THEN
      ! WRITE(std_out,FMT='(a)') 'OS detected as LINUX'
      is_OS_linux = .TRUE.
    ELSE
      ! WRITE(std_out,FMT='(a)') 'OS detected as windows'
      is_OS_linux = .FALSE.
    END IF

    RETURN
  END FUNCTION is_OS_linux


  !-----------------------------------------------------------------------------
  !> Converts LOGICAL to INTEGER.
  !! LOGICAL .TRUE. is converted to 1;
  !! LOGICAL .FALSE. is converted to 0.
  PURE ELEMENTAL FUNCTION bool2int(boolvar) RESULT(intvar)
    LOGICAL, INTENT(IN) ::  boolvar

    INTEGER :: intvar

    IF ( boolvar.eqv..TRUE.) THEN
      intvar = 1
    ELSE
      intvar = 0
    END IF

    RETURN
  END FUNCTION bool2int


  !-----------------------------------------------------------------------------
  !> Returns a string of width `linewidth`, with 'title' centred. The default
  !! character to print either side of 'title' is ' ', but this can be replaced
  !! with the optional character argument lchar.
  PURE FUNCTION titleline(title,lchar) RESULT(reschar)
    CHARACTER(len=*), INTENT(IN) :: title
    CHARACTER(len=1), INTENT(IN), OPTIONAL :: lchar

    CHARACTER(:), ALLOCATABLE :: reschar

    CHARACTER(len=1) :: repeatchar
    INTEGER :: firstlength

    IF (present(lchar)) THEN
      repeatchar=lchar
    ELSE
      repeatchar=' '
    END IF

    IF(len(title).lt.linelength) THEN
      firstlength = linelength/2-len(title)/2 - 1
      reschar = REPEAT(repeatchar,firstlength)//' '//title//' '//REPEAT(repeatchar,linelength-firstlength-len(title)-2)
    ELSE
      reschar = title
    END IF

    RETURN
  END FUNCTION titleline


  !-----------------------------------------------------------------------------
  !> Returns a horizontal CHARACTER break-line. When called, this returns a
  !! horizontal CHARACTER break-line of width `linewidth` characters. Default
  !! character is '-' but this can optionally be changed.
  PURE FUNCTION horizontalline(lchar) RESULT(reschar)
    CHARACTER(:), ALLOCATABLE :: reschar
    CHARACTER(len=1), INTENT(IN), OPTIONAL :: lchar

    CHARACTER(len=1) :: repeatchar

    IF (PRESENT(lchar)) THEN
      repeatchar = lchar
    ELSE
      repeatchar = '-'
    END IF

    reschar = REPEAT(repeatchar,linelength)

    RETURN
  END FUNCTION horizontalline


  !-----------------------------------------------------------------------------
  !> Returns a horizontal CHARACTER break-line. When called, this returns a
  !! horizontal CHARACTER break-line of width `linewidth` characters. Default
  !! character is '-' but this can optionally be changed.
  PURE FUNCTION halfhorizontalline(lchar) RESULT(reschar)
    CHARACTER(:), ALLOCATABLE :: reschar
    CHARACTER(len=1), INTENT(IN), OPTIONAL :: lchar

    CHARACTER(len=1) :: repeatchar

    IF (PRESENT(lchar)) THEN
      repeatchar = lchar
    ELSE
      repeatchar = '-'
    END IF

    reschar = REPEAT(repeatchar,linelength/2) !intentional floor div

    RETURN
  END FUNCTION halfhorizontalline


  !-----------------------------------------------------------------------------
  !> A simple function to convert a number of type real to a character type of
  !! length 128.
  PURE CHARACTER(len=128) FUNCTION real2str(num)
    REAL(wp), INTENT(IN) :: num
    WRITE(real2str,*) num
    RETURN
  END FUNCTION


  !-----------------------------------------------------------------------------
  !> A simple function to convert a number of type integer to a character type
  !! of length 128.
  PURE CHARACTER(len=128) FUNCTION int2str(num)
    INTEGER, INTENT(IN) :: num
    WRITE(int2str,*) num
    RETURN
  END FUNCTION


  !-----------------------------------------------------------------------------
  !> A simple function to check whether a vector of values are in ascending
  !! order. If the values are in ascending order, then this function will return
  !! .TRUE., if the values are not, then function will return .FALSE.
  PURE LOGICAL FUNCTION is_ascending(vector)
    REAL(wp), INTENT(IN) :: vector(:)

    REAL(wp) :: prev
    INTEGER :: it1

    is_ascending = .TRUE. ! assume vector elements are ascending

    prev = vector(1)
    DO it1=2, size(vector)
      IF (vector(it1)>prev) THEN
        prev=vector(it1)
      ELSE
        is_ascending=.FALSE.
        RETURN
      END IF
    END DO

    RETURN
  END FUNCTION is_ascending


END MODULE mo_parsec_misc


