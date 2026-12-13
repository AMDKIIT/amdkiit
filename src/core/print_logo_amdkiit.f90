! Prints the AMDKIIT start-up banner: a lion face drawn with '*', the
! AMDKIIT block letters, the program description, then VERSION and
! Binary Build date.
!
! The text is stored with '`' in place of each backslash, which is put back at
! run time with achar(92). Some compilers (for example nvfortran without
! -Mbackslash) read a backslash inside a string as an escape, so the source
! avoids it.
subroutine print_logo_amdkiit()
  USE version
  implicit none
  integer, parameter :: nlines = 42
  integer, parameter :: linelen = 107
  integer :: i, j
  character(len=linelen) :: line
  character(len=linelen), parameter :: logo(nlines) = [character(len=linelen) :: &
    '                                          *****   **     **   *****                                        ',&
    '                                     ***************** *****************                                   ',&
    '                               ****************  ***********  ****************                             ',&
    '                             ***     ************ ********* ************     ***                           ',&
    '                            **   ****       ***  *  *****  *  ***       ****   **                          ',&
    '                            **  ********  *********  ***  *********  ********  **                          ',&
    '                           ****  ****   ******   ***********   ******   ****  ****                         ',&
    '                         ***********  ******         ***         ******  ***********                       ',&
    '                          ********   *****            *            *****   ********                        ',&
    '                         *****        ***                           ***        *****                       ',&
    '                        *******    *****  *******           *******  *****    *******                      ',&
    '                       ** ***  *********    ** ****       **** **    *********  *** **                     ',&
    '                         *** *****  ****        **         **        ****  ***** ***                       ',&
    '                        ******    *******       *           *       *******    ******                      ',&
    '                       ******  ****  ******                       ******  ****  ******                     ',&
    '                       ***** ***   **********    ****   ****    **********   *** *****                     ',&
    '                       ** *****   **** ******     *********     ****** ****   ***** **                     ',&
    '                         *****   ***  ******         ***         ******  ***   *****                       ',&
    '                          *** * ***  **  ****         *         ****  **  *** * ***                        ',&
    '                          *** *****  *  ******      *****      ******  *  ***** ***                        ',&
    '                           *  ******    ***********       ***********    ******  *                         ',&
    '                              *******  *********             *********  *******                            ',&
    '                               *** ***  *** ***               *** ***  *** ***                             ',&
    '                                ** **** *** ***** * *   * * ***** *** **** **                              ',&
    '                                    ********  *******   *******  ********                                  ',&
    '                                      *******   *************   *******                                    ',&
    '                                        *******   *********   *******                                      ',&
    '                                              ***  *******  ***                                            ',&
    '                                                *    ***    *                                              ',&
    '                                                      *                                                    ',&
    '                                                                                                           ',&
    '                     ____         ___    ___   _________     __    __   __   __   ____________             ',&
    '                   /  __  `      |   `  /   | |   ____  `   |  |  /  / |  | |  | |____    ____|            ',&
    '                  /  /  `  `     |    `/    | |  |    `  `  |  | /  /  |  | |  |      |  |                 ',&
    '                 /  /____`  `    |  |`  /|  | |  |     |  | |  |/  /   |  | |  |      |  |                 ',&
    '                /  ________  `   |  | `/ |  | |  |     |  | |  |`  `   |  | |  |      |  |                 ',&
    '               /  /        `  `  |  |    |  | |  |____/  /  |  | `  `  |  | |  |      |  |                 ',&
    '              /__/          `__` |__|    |__| |_________/   |__|  `__` |__| |__|      |__|                 ',&
    '                                                                                                           ',&
    '  ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~',&
    '              A Plane Wave DFT Program for Ab Initio Dynamics at Higher Rungs of DFT Functionals           ',&
    '  ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~' ]

  do i = 1, nlines
    line = logo(i)
    do j = 1, linelen
      if (line(j:j) == '`') line(j:j) = achar(92)
    end do
    write(6, '(a)') trim(line)
  end do

  write(6,*)
  write(6,"(4A)")repeat(" ", 35),"**  VERSION :",trim(project_ver),"  **"
  write(6,*)
  write(6,"(4A)")repeat(" ", 26),"Binary Build date :",compilation_time ,repeat(" ",38)
  write(6,"(A)")repeat("*", 93)

end subroutine print_logo_amdkiit
