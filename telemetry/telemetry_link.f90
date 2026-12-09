!=====================================================================!
! TELEMETRY: the link between a program and the page that runs it.
!
! A program declares each entry of its setup once (declare).
! An entry has a name, its group on the page, a default, bounds or
! choices, and its meaning.
! An entry may apply under one choice of another entry alone, for
! example applies='model=navier_stokes', or under any of several
! choices separated by |, for example
! applies='mean_lift_law=at_least|within', or under any of several
! such conditions separated by commas, for example
! applies='blade_0=beam|plate,blade_90=beam|plate'.
! An entry of points takes a list of points of one dimension, each
! coordinate within its bounds, the number of points within its least
! and most. Its value is the coordinates in order, x y of the first
! point, then of the second, separated by spaces or commas.
! An entry of points may name its coordinates as the columns of a
! table, a point a row: each column a number, a whole number or a
! choice of words, for example the intervals of a march, each of a
! scheme, an order and a step. Its value is the rows in order, a
! choice by its word, and its default is written as its value is.
!
!      call setup % declare('intervals', 'march', 'dirk 4 0.025, bdf 2 0.02', 'the intervals', &
!           & columns=[character(len=8) :: 'scheme', 'order', 'step'], &
!           & choices=[character(len=16) :: 'dirk|bdf|adams', '', ''], &
!           & low=[0.0_dp, 1.0_dp, 0.0_dp], high=[0.0_dp, 6.0_dp, 1.0_dp], least=1, most=64, &
!           & whole=[.false., .true., .false.])
!      schemes = setup % words('intervals', 'scheme')
!      steps   = setup % column('intervals', 'step')
!
! An entry of text takes the rest of its line, one pair of enclosing
! quotes removed, for example the name of a directory.
!
! receive reads the command line.
! With --describe the program writes its entries as one JSON object
! and stops. The page draws its panel from them. The service checks
! the page's values against them.
! Otherwise each argument is name=value, or the name of a file of such
! lines.
! Each value is checked against its entry. The program stops with the
! reason at a name it does not declare, a value of another kind, a
! value past a bound, or a word that is not a choice.
! An entry no argument names takes its default.
!
! A program writes its records to a file of JSON lines (downlink), one
! object a line: the record's kind, then its named numbers and words.
! The page reads them through the service as they are written.
!
!      type(command)  :: setup
!      type(downlink) :: link
!      call setup % declare('mach', 'physics', 0.3_dp, 'the Mach number of the stream', &
!           &               low=0.0_dp, open_low=.true.)
!      call setup % receive('pitching_plunging_airfoil')
!      mach = setup % number('mach')
!      call link % open('records.jsonl')
!      call link % begin('instant')
!      call link % put('t', t)
!      call link % send()
!
! The module uses the precision of src alone. Programs of physics/ and
! of engineering/ use it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module telemetry_link

  use util_precision, only : dp

  implicit none

  private
  public :: command, downlink

  ! the kinds of an entry
  integer, parameter :: KIND_REAL = 1, KIND_INTEGER = 2, KIND_CHOICE = 3, KIND_POINTS = 4, KIND_TEXT = 5
  character(len=7), parameter :: KIND_NAME(5) = ['real   ', 'integer', 'choice ', 'points ', 'text   ']

  !-------------------------------------------------------------------!
  ! One entry of a setup: its declaration and the value received
  !-------------------------------------------------------------------!

  type :: entry
     character(len=:), allocatable :: name, group, meaning, applies
     integer                       :: kind     = KIND_REAL
     real(dp)                      :: default  = 0.0_dp
     real(dp)                      :: low      = 0.0_dp
     real(dp)                      :: high     = 0.0_dp
     logical                       :: has_low  = .false., has_high = .false.
     logical                       :: open_low = .false., open_high = .false.
     integer                       :: step     = 1
     character(len=32), allocatable :: choices(:)
     ! the default of an entry of choices or of text
     character(len=:), allocatable :: chosen_default
     ! an entry of points: the default, a column a point; the bounds of
     ! each coordinate; the least and the most number of points
     real(dp)         , allocatable :: default_points(:,:), box_low(:), box_high(:)
     integer                        :: least = 0, most = 0
     ! an entry of points whose coordinates are the columns of a table:
     ! the name of each, its words separated by | where it is a choice
     ! (a point holds the number of the word) and '' where it is a
     ! number, and whether it is whole
     character(len=32) , allocatable :: column_names(:)
     character(len=256), allocatable :: column_choices(:)
     logical           , allocatable :: column_whole(:)
     ! the value received
     real(dp)                      :: value = 0.0_dp
     ! the word of an entry of choices or of text
     character(len=:), allocatable :: chosen
     real(dp)        , allocatable :: points(:,:)
  end type entry

  !-------------------------------------------------------------------!
  ! The setup of a program: its entries, declared, then received
  !-------------------------------------------------------------------!

  type :: command
     character(len=:), allocatable :: program
     type(entry)     , allocatable :: entries(:)
   contains
     procedure, private :: declare_real, declare_integer, declare_choice, declare_points, declare_text, declare_table
     generic            :: declare => declare_real, declare_integer, declare_choice, declare_points, declare_text, &
          &                           declare_table
     procedure          :: receive
     procedure          :: number
     procedure          :: whole
     procedure          :: word
     procedure          :: points
     procedure          :: column
     procedure          :: words
     procedure          :: applies
     procedure          :: describe
     procedure          :: send => send_setup
     procedure, private :: find
     procedure, private :: find_column
     procedure, private :: assign
     procedure, private :: append
  end type command

  !-------------------------------------------------------------------!
  ! The records of a program: a file of JSON lines, one record a line
  !-------------------------------------------------------------------!

  type :: downlink
     ! the unit of the file; open(newunit=...) gives a negative unit,
     ! so whether the file is open is stated apart
     integer                       :: unit   = 0
     logical                       :: opened = .false.
     character(len=:), allocatable :: line
   contains
     procedure          :: open  => link_open
     procedure          :: begin => link_begin
     procedure, private :: put_number, put_numbers, put_whole, put_wholes, put_word, put_words, put_points
     generic            :: put   => put_number, put_numbers, put_whole, put_wholes, put_word, put_words, put_points
     procedure          :: send  => link_send
     procedure          :: close => link_close
  end type downlink

contains

  !===================================================================!
  ! Declares an entry of real values, bounded below by low and above by
  ! high where given, the bound open where open_low or open_high
  !===================================================================!

  subroutine declare_real(this, name, group, default, meaning, low, high, open_low, open_high, applies)

    class(command)  , intent(inout)        :: this
    character(len=*), intent(in)           :: name, group, meaning
    real(dp)        , intent(in)           :: default
    real(dp)        , intent(in), optional :: low, high
    logical         , intent(in), optional :: open_low, open_high
    character(len=*), intent(in), optional :: applies

    type(entry) :: e

    e = declared(name, group, meaning, KIND_REAL, applies)
    e % default = default
    e % value   = default
    if (present(low)) then
       e % has_low = .true.
       e % low     = low
    end if
    if (present(high)) then
       e % has_high = .true.
       e % high     = high
    end if
    if (present(open_low))  e % open_low  = open_low
    if (present(open_high)) e % open_high = open_high
    call this % append(e)

  end subroutine declare_real

  !===================================================================!
  ! Declares an entry of whole numbers, bounded below by low and above
  ! by high where given, low + k step for k = 0, 1, ... where step is
  ! given
  !===================================================================!

  subroutine declare_integer(this, name, group, default, meaning, low, high, step, applies)

    class(command)  , intent(inout)        :: this
    character(len=*), intent(in)           :: name, group, meaning
    integer         , intent(in)           :: default
    integer         , intent(in), optional :: low, high, step
    character(len=*), intent(in), optional :: applies

    type(entry) :: e

    e = declared(name, group, meaning, KIND_INTEGER, applies)
    e % default = real(default, dp)
    e % value   = real(default, dp)
    if (present(low)) then
       e % has_low = .true.
       e % low     = real(low, dp)
    end if
    if (present(high)) then
       e % has_high = .true.
       e % high     = real(high, dp)
    end if
    if (present(step)) e % step = step
    call this % append(e)

  end subroutine declare_integer

  !===================================================================!
  ! Declares an entry of words, one of choices, each given alone or
  ! several joined by |, as the columns of a table give them
  !===================================================================!

  subroutine declare_choice(this, name, group, default, choices, meaning, applies)

    class(command)  , intent(inout)        :: this
    character(len=*), intent(in)           :: name, group, default, meaning
    character(len=*), intent(in)           :: choices(:)
    character(len=*), intent(in), optional :: applies

    type(entry) :: e
    integer     :: k, n

    e = declared(name, group, meaning, KIND_CHOICE, applies)
    allocate(e % choices(0))
    do k = 1, size(choices)
       e % choices = [character(len=32) :: e % choices, &
            & (trim(adjustl(alternative(trim(choices(k)), n))), n = 1, num_alternatives(trim(choices(k))))]
    end do
    if (.not. any(e % choices == trim(default))) then
       error stop 'telemetry_link: the default of ' // name // ' is not one of its choices'
    end if
    e % chosen_default = trim(default)
    e % chosen         = trim(default)
    call this % append(e)

  end subroutine declare_choice

  !===================================================================!
  ! Declares an entry of points: default(:, k) the point k, each
  ! coordinate c within low(c) and high(c), from least to most points.
  ! A default outside these bounds stops the program, since the page
  ! and the service would refuse it.
  !===================================================================!

  subroutine declare_points(this, name, group, default, meaning, low, high, least, most, applies)

    class(command)  , intent(inout)        :: this
    character(len=*), intent(in)           :: name, group, meaning
    real(dp)        , intent(in)           :: default(:,:), low(:), high(:)
    integer         , intent(in)           :: least, most
    character(len=*), intent(in), optional :: applies

    type(entry) :: e
    integer     :: c

    if (size(low) /= size(default, 1) .or. size(high) /= size(default, 1)) then
       error stop 'telemetry_link: the points of ' // name // ' and their bounds differ in dimension'
    end if
    if (least < 1 .or. most < least) error stop 'telemetry_link: the number of points of ' // name // &
         & ' is from least to most, least at least 1'
    if (size(default, 2) < least .or. size(default, 2) > most) then
       error stop 'telemetry_link: the default of ' // name // ' has too few or too many points'
    end if
    do c = 1, size(low)
       if (any(default(c, :) < low(c)) .or. any(default(c, :) > high(c))) then
          error stop 'telemetry_link: a point of the default of ' // name // ' is outside its bounds'
       end if
    end do
    e = declared(name, group, meaning, KIND_POINTS, applies)
    e % default_points = default
    e % points         = default
    e % box_low        = low
    e % box_high       = high
    e % least          = least
    e % most           = most
    call this % append(e)

  end subroutine declare_points

  !===================================================================!
  ! Declares an entry of points whose coordinates are the columns of a
  ! table, a point a row: the name of each column, its choices
  ! separated by | ('' for a number) and, for a number, its bounds
  ! low(c) and high(c) and whether it is whole. The default is written
  ! as a setup writes the value, the rows in order, a choice by its
  ! word; one the entry refuses stops the program.
  !===================================================================!

  subroutine declare_table(this, name, group, default, meaning, columns, choices, low, high, least, most, whole, &
       & applies)

    class(command)  , intent(inout)        :: this
    character(len=*), intent(in)           :: name, group, default, meaning, columns(:), choices(:)
    real(dp)        , intent(in)           :: low(:), high(:)
    integer         , intent(in)           :: least, most
    logical         , intent(in), optional :: whole(:)
    character(len=*), intent(in), optional :: applies

    type(entry) :: e
    integer     :: c

    if (size(choices) /= size(columns) .or. size(low) /= size(columns) .or. size(high) /= size(columns)) then
       error stop 'telemetry_link: the columns of ' // name // ', their choices and their bounds differ in number'
    end if
    if (least < 1 .or. most < least) error stop 'telemetry_link: the number of rows of ' // name // &
         & ' is from least to most, least at least 1'
    e = declared(name, group, meaning, KIND_POINTS, applies)
    e % column_names   = columns
    e % column_choices = choices
    e % column_whole   = spread(.false., 1, size(columns))
    if (present(whole)) e % column_whole = whole
    e % box_low        = low
    e % box_high       = high
    e % least          = least
    e % most           = most

    ! a choice is held by the number of its word
    do c = 1, size(columns)
       if (len_trim(choices(c)) == 0) cycle
       e % box_low(c)  = 1.0_dp
       e % box_high(c) = num_alternatives(trim(choices(c)))
    end do
    call assign_points(e, default, 'the default of ' // name)
    e % default_points = e % points
    call this % append(e)

  end subroutine declare_table

  !===================================================================!
  ! Declares an entry of text: any word, a name of a file or of a
  ! directory, or none
  !===================================================================!

  subroutine declare_text(this, name, group, default, meaning, applies)

    class(command)  , intent(inout)        :: this
    character(len=*), intent(in)           :: name, group, default, meaning
    character(len=*), intent(in), optional :: applies

    type(entry) :: e

    e = declared(name, group, meaning, KIND_TEXT, applies)
    e % chosen_default = trim(default)
    e % chosen         = trim(default)
    call this % append(e)

  end subroutine declare_text

  !===================================================================!
  ! Returns an entry with its name, group, meaning, kind and condition
  !===================================================================!

  function declared(name, group, meaning, kind, applies) result(e)

    character(len=*), intent(in)           :: name, group, meaning
    integer         , intent(in)           :: kind
    character(len=*), intent(in), optional :: applies
    type(entry)                            :: e

    e % name    = trim(name)
    e % group   = trim(group)
    e % meaning = trim(meaning)
    e % kind    = kind
    e % applies = ''
    if (present(applies)) e % applies = trim(applies)

  end function declared

  !===================================================================!
  ! Appends an entry; a name declared twice stops the program
  !===================================================================!

  subroutine append(this, e)

    class(command), intent(inout) :: this
    type(entry)   , intent(in)    :: e

    if (.not. allocated(this % entries)) allocate(this % entries(0))
    if (this % find(e % name) > 0) error stop 'telemetry_link: the entry ' // e % name // ' is declared twice'
    this % entries = [this % entries, e]

  end subroutine append

  !===================================================================!
  ! Returns the index of the entry of a name, 0 for none
  !===================================================================!

  integer function find(this, name)

    class(command)  , intent(in) :: this
    character(len=*), intent(in) :: name

    integer :: k

    find = 0
    if (.not. allocated(this % entries)) return
    do k = 1, size(this % entries)
       if (this % entries(k) % name == trim(adjustl(name))) then
          find = k
          return
       end if
    end do

  end function find

  !===================================================================!
  ! Returns the choice n of the choices of a condition, the choices
  ! separated by |
  !===================================================================!

  function alternative(choices, n) result(choice)

    character(len=*), intent(in)  :: choices
    integer         , intent(in)  :: n
    character(len=:), allocatable :: choice

    integer :: start, bar, k

    start = 1
    do k = 1, n - 1
       start = start + index(choices(start:), '|')
    end do
    bar = index(choices(start:), '|')
    if (bar == 0) then
       choice = choices(start:)
    else
       choice = choices(start:start + bar - 2)
    end if

  end function alternative

  !===================================================================!
  ! Returns the number of the conditions of an entry, separated by
  ! commas, and the condition c of them
  !===================================================================!

  integer function num_conditions(conditions)

    character(len=*), intent(in) :: conditions

    integer :: k

    num_conditions = 1 + count([(conditions(k:k) == ',', k = 1, len(conditions))])

  end function num_conditions

  function nth_condition(conditions, c) result(condition)

    character(len=*), intent(in)  :: conditions
    integer         , intent(in)  :: c
    character(len=:), allocatable :: condition

    integer :: start, comma, k

    start = 1
    do k = 1, c - 1
       start = start + index(conditions(start:), ',')
    end do
    comma = index(conditions(start:), ',')
    if (comma == 0) then
       condition = trim(adjustl(conditions(start:)))
    else
       condition = trim(adjustl(conditions(start:start + comma - 2)))
    end if

  end function nth_condition

  !===================================================================!
  ! Returns the number of the choices of a condition
  !===================================================================!

  integer function num_alternatives(choices)

    character(len=*), intent(in) :: choices

    integer :: k

    num_alternatives = 1 + count([(choices(k:k) == '|', k = 1, len(choices))])

  end function num_alternatives

  !===================================================================!
  ! Reads the command line of the program: --describe writes the
  ! entries and stops; each other argument is name=value or a file of
  ! such lines, a line of a file blank or beginning with # read as none
  !===================================================================!

  subroutine receive(this, program)

    class(command)  , intent(inout) :: this
    character(len=*), intent(in)    :: program

    character(len=:), allocatable :: item, line, condition
    integer                       :: k, length, unit, status, i, n, c

    this % program = trim(program)
    if (.not. allocated(this % entries)) allocate(this % entries(0))
    ! each condition names a declared entry of choices, and choices of it
    do k = 1, size(this % entries)
       if (len(this % entries(k) % applies) == 0) cycle
       do c = 1, num_conditions(this % entries(k) % applies)
          condition = nth_condition(this % entries(k) % applies, c)
          i = index(condition, '=')
          if (i == 0) error stop 'telemetry_link: a condition reads name=choice: ' // condition
          associate (other => this % find(condition(:i - 1)))
            if (other == 0) error stop 'telemetry_link: a condition names no entry: ' // condition
            if (this % entries(other) % kind /= KIND_CHOICE) then
               error stop 'telemetry_link: a condition names an entry without choices: ' // condition
            end if
            associate (choices => condition(i + 1:))
              do n = 1, num_alternatives(choices)
                 if (.not. any(this % entries(other) % choices == alternative(choices, n))) then
                    error stop 'telemetry_link: a condition names no choice of its entry: ' // condition
                 end if
              end do
            end associate
          end associate
       end do
    end do

    do k = 1, command_argument_count()
       call get_command_argument(k, length=length)
       allocate(character(len=length) :: item)
       call get_command_argument(k, item)
       if (item == '--describe') then
          call this % describe()
          stop
       end if
       if (index(item, '=') > 0) then
          call this % assign(item, 'the command line')
       else
          open(newunit=unit, file=item, status='old', action='read', iostat=status)
          if (status /= 0) error stop 'telemetry_link: no setup file ' // item
          do
             call next_line(unit, line, status)
             if (status /= 0) exit
             line = trim(adjustl(line))
             if (len(line) == 0) cycle
             if (line(1:1) == '#') cycle
             call this % assign(line, item)
          end do
          close(unit)
       end if
       deallocate(item)
    end do

  end subroutine receive

  !===================================================================!
  ! Reads the next line of a file, of any length, in pieces. A line of
  ! a fixed buffer would lose its end without a message past the
  ! buffer's length, and a list of points can be long.
  !===================================================================!

  subroutine next_line(unit, line, status)

    integer                      , intent(in)  :: unit
    character(len=:), allocatable, intent(out) :: line
    integer                      , intent(out) :: status

    character(len=256) :: piece
    integer            :: length

    line = ''
    do
       read(unit, '(a)', advance='no', iostat=status, size=length) piece
       line = line // piece(:length)
       if (is_iostat_eor(status)) then
          status = 0
          return
       end if
       ! the last line of a file without an end of line
       if (is_iostat_end(status) .and. len(line) > 0) then
          status = 0
          return
       end if
       if (status /= 0) return
    end do

  end subroutine next_line

  !===================================================================!
  ! Sets the entry a line name=value names, checked against its
  ! declaration; source names where the line comes from
  !===================================================================!

  subroutine assign(this, line, source)

    class(command)  , intent(inout) :: this
    character(len=*), intent(in)    :: line, source

    character(len=:), allocatable :: name, text, reason
    real(dp)                      :: v
    integer                       :: i, k, status

    i    = index(line, '=')
    name = trim(adjustl(line(:i - 1)))
    text = trim(adjustl(line(i + 1:)))
    k    = this % find(name)
    if (k == 0) then
       error stop 'telemetry_link: ' // source // ' names ' // name // ', which ' // this % program // &
            & ' does not declare'
    end if
    associate (e => this % entries(k))
      if (e % kind == KIND_CHOICE) then
         if (.not. any(e % choices == text)) then
            reason = 'telemetry_link: ' // name // ' is one of ' // choice_list(e % choices) // &
                 & '; ' // source // ' gives ' // text
            error stop reason
         end if
         e % chosen = text
         return
      end if
      if (e % kind == KIND_TEXT) then
         e % chosen = unquoted(text)
         return
      end if
      if (e % kind == KIND_POINTS) then
         call assign_points(e, text, source)
         return
      end if
      read(text, *, iostat=status) v
      if (status /= 0 .or. v /= v .or. abs(v) > huge(v)) then
         error stop 'telemetry_link: ' // name // ' takes a finite number; ' // source // ' gives ' // text
      end if
      if (e % kind == KIND_INTEGER) then
         if (v /= aint(v)) error stop 'telemetry_link: ' // name // ' takes a whole number; ' // source // &
              & ' gives ' // text
         if (e % has_low) then
            if (mod(nint(v - e % low), e % step) /= 0) then
               reason = 'telemetry_link: ' // name // ' is ' // short_text(e % low) // ' plus a multiple of ' // &
                    & whole_text(e % step) // '; ' // source // ' gives ' // text
               error stop reason
            end if
         end if
      end if
      if (e % has_low) then
         if (v < e % low .or. (e % open_low .and. v == e % low)) then
            reason = 'telemetry_link: ' // name // ' is ' // trim(merge('above   ', 'at least', e % open_low)) // ' ' // &
                 & short_text(e % low) // '; ' // source // ' gives ' // text
            error stop reason
         end if
      end if
      if (e % has_high) then
         if (v > e % high .or. (e % open_high .and. v == e % high)) then
            reason = 'telemetry_link: ' // name // ' is ' // trim(merge('below  ', 'at most', e % open_high)) // ' ' // &
                 & short_text(e % high) // '; ' // source // ' gives ' // text
            error stop reason
         end if
      end if
      e % value = v
    end associate

  end subroutine assign

  !===================================================================!
  ! Sets an entry of points from the text of its coordinates.
  ! Commas, semicolons and brackets separate as spaces do.
  ! Each coordinate is one number of digits, signs, a point and an
  ! exponent: a repeat count 3*0.5, a slash, NaN or Infinity would
  ! otherwise be read as numbers by Fortran's list input.
  ! The program stops with the reason at a coordinate that is not a
  ! finite number, a number of coordinates that is not a multiple of
  ! the dimension, too few or too many points, or a coordinate past its
  ! bounds.
  !===================================================================!

  subroutine assign_points(e, text, source)

    type(entry)     , intent(inout) :: e
    character(len=*), intent(in)    :: text, source

    character(len=:), allocatable :: spaced, reason
    real(dp)        , allocatable :: coordinates(:)
    real(dp)                      :: v
    integer                       :: i, first, n, d, status, k, c

    spaced = text
    do i = 1, len(spaced)
       if (index(',;[]()', spaced(i:i)) > 0) spaced(i:i) = ' '
    end do
    allocate(coordinates(0))
    i = 1
    do
       do while (i <= len(spaced))
          if (spaced(i:i) /= ' ') exit
          i = i + 1
       end do
       if (i > len(spaced)) exit
       first = i
       do while (i <= len(spaced))
          if (spaced(i:i) == ' ') exit
          i = i + 1
       end do
       ! the column of the token, in a table
       d = size(e % box_low)
       c = mod(size(coordinates), d) + 1
       associate (token => spaced(first:i - 1))
         if (is_choice(e, c)) then
            ! a choice, by the number of its word
            v = 0.0_dp
            do k = 1, num_alternatives(trim(e % column_choices(c)))
               if (alternative(trim(e % column_choices(c)), k) == token) v = k
            end do
            if (v == 0.0_dp) then
               reason = 'telemetry_link: the ' // trim(e % column_names(c)) // ' of each row of ' // e % name // &
                    & ' is one of ' // trim(e % column_choices(c)) // '; ' // source // ' gives ' // token // &
                    & ' at row ' // whole_text(size(coordinates) / d + 1)
               error stop reason
            end if
         else
            status = 1
            if (verify(token, '0123456789+-.eEdD') == 0) read(token, *, iostat=status) v
            if (status == 0) status = merge(0, 1, v == v .and. abs(v) <= huge(v))
            if (status /= 0) then
               reason = 'telemetry_link: ' // e % name // ' takes finite numbers; ' // source // ' gives ' // &
                    & token // ' as its number ' // whole_text(size(coordinates) + 1)
               error stop reason
            end if
            if (is_whole(e, c) .and. v /= aint(v)) then
               reason = 'telemetry_link: the ' // trim(e % column_names(c)) // ' of each row of ' // e % name // &
                    & ' is a whole number; ' // source // ' gives ' // token // ' at row ' // &
                    & whole_text(size(coordinates) / d + 1)
               error stop reason
            end if
         end if
       end associate
       coordinates = [coordinates, v]
    end do

    d = size(e % box_low)
    if (mod(size(coordinates), d) /= 0) then
       reason = 'telemetry_link: ' // e % name // ' takes ' // whole_text(d) // ' numbers a point; ' // source // &
            & ' gives ' // whole_text(size(coordinates)) // ' numbers'
       error stop reason
    end if
    n = size(coordinates) / d
    if (n < e % least .or. n > e % most) then
       reason = 'telemetry_link: ' // e % name // ' takes from ' // whole_text(e % least) // ' to ' // &
            & whole_text(e % most) // ' points; ' // source // ' gives ' // whole_text(n)
       error stop reason
    end if
    do k = 1, n
       do c = 1, d
          v = coordinates((k - 1) * d + c)
          if (v < e % box_low(c) .or. v > e % box_high(c)) then
             reason = 'telemetry_link: coordinate ' // whole_text(c) // ' of each point of ' // e % name // &
                  & ' is from ' // short_text(e % box_low(c)) // ' to ' // short_text(e % box_high(c)) // '; ' // &
                  & source // ' gives ' // short_text(v) // ' at point ' // whole_text(k)
             error stop reason
          end if
       end do
    end do
    e % points = reshape(coordinates, [d, n])

  end subroutine assign_points

  !===================================================================!
  ! Returns the real value of an entry
  !===================================================================!

  real(dp) function number(this, name)

    class(command)  , intent(in) :: this
    character(len=*), intent(in) :: name

    integer :: k

    k = this % find(name)
    if (k == 0) error stop 'telemetry_link: no entry ' // name
    if (this % entries(k) % kind == KIND_CHOICE .or. this % entries(k) % kind == KIND_TEXT) &
         & error stop 'telemetry_link: the entry ' // name // ' is a word'
    if (this % entries(k) % kind == KIND_POINTS) error stop 'telemetry_link: the entry ' // name // &
         & ' is a list of points'
    number = this % entries(k) % value

  end function number

  !===================================================================!
  ! Returns the whole value of an entry of whole numbers
  !===================================================================!

  integer function whole(this, name)

    class(command)  , intent(in) :: this
    character(len=*), intent(in) :: name

    integer :: k

    k = this % find(name)
    if (k == 0) error stop 'telemetry_link: no entry ' // name
    if (this % entries(k) % kind /= KIND_INTEGER) error stop 'telemetry_link: the entry ' // name // &
         & ' is not of whole numbers'
    whole = nint(this % entries(k) % value)

  end function whole

  !===================================================================!
  ! Returns the choice of an entry of words, or the text of an entry of
  ! text
  !===================================================================!

  function word(this, name) result(chosen)

    class(command)  , intent(in)  :: this
    character(len=*), intent(in)  :: name
    character(len=:), allocatable :: chosen

    integer :: k

    k = this % find(name)
    if (k == 0) error stop 'telemetry_link: no entry ' // name
    if (this % entries(k) % kind /= KIND_CHOICE .and. this % entries(k) % kind /= KIND_TEXT) &
         & error stop 'telemetry_link: the entry ' // name // ' is not of words'
    chosen = this % entries(k) % chosen

  end function word

  !===================================================================!
  ! Returns the points of an entry of points, a column a point
  !===================================================================!

  function points(this, name) result(value)

    class(command)  , intent(in) :: this
    character(len=*), intent(in) :: name
    real(dp)        , allocatable :: value(:,:)

    integer :: k

    k = this % find(name)
    if (k == 0) error stop 'telemetry_link: no entry ' // name
    if (this % entries(k) % kind /= KIND_POINTS) error stop 'telemetry_link: the entry ' // name // &
         & ' is not of points'
    value = this % entries(k) % points

  end function points

  !===================================================================!
  ! Returns a column of numbers of a table, a value a row
  !===================================================================!

  function column(this, name, of) result(value)

    class(command)  , intent(in)  :: this
    character(len=*), intent(in)  :: name, of
    real(dp)        , allocatable :: value(:)

    integer :: k, c

    call this % find_column(name, of, k, c)
    if (is_choice(this % entries(k), c)) error stop 'telemetry_link: the column ' // of // ' of ' // name // &
         & ' is of words'
    value = this % entries(k) % points(c, :)

  end function column

  !===================================================================!
  ! Returns a column of choices of a table, a word a row
  !===================================================================!

  function words(this, name, of) result(value)

    class(command)   , intent(in)  :: this
    character(len=*) , intent(in)  :: name, of
    character(len=32), allocatable :: value(:)

    integer :: k, c, r

    call this % find_column(name, of, k, c)
    associate (e => this % entries(k))
      if (.not. is_choice(e, c)) error stop 'telemetry_link: the column ' // of // ' of ' // name // ' is of numbers'
      allocate(value(size(e % points, 2)))
      do r = 1, size(value)
         value(r) = alternative(trim(e % column_choices(c)), nint(e % points(c, r)))
      end do
    end associate

  end function words

  !===================================================================!
  ! Returns the index of the entry of a table and of its column of a
  ! name; a name that is neither stops the program
  !===================================================================!

  subroutine find_column(this, name, of, k, c)

    class(command)  , intent(in)  :: this
    character(len=*), intent(in)  :: name, of
    integer         , intent(out) :: k, c

    k = this % find(name)
    if (k == 0) error stop 'telemetry_link: no entry ' // name
    if (.not. allocated(this % entries(k) % column_names)) error stop 'telemetry_link: the entry ' // name // &
         & ' is not a table'
    c = findloc(this % entries(k) % column_names, of, 1)
    if (c == 0) error stop 'telemetry_link: the table ' // name // ' has no column ' // of

  end subroutine find_column

  !===================================================================!
  ! Returns whether an entry applies: under one of its conditions at
  ! least, the other entry's word is one of the choices of the
  ! condition; or it has no condition
  !===================================================================!

  logical function applies(this, name)

    class(command)  , intent(in) :: this
    character(len=*), intent(in) :: name

    character(len=:), allocatable :: condition
    integer                       :: k, i, n, c

    k = this % find(name)
    if (k == 0) error stop 'telemetry_link: no entry ' // name
    applies = .true.
    if (len(this % entries(k) % applies) == 0) return
    applies = .false.
    do c = 1, num_conditions(this % entries(k) % applies)
       condition = nth_condition(this % entries(k) % applies, c)
       i = index(condition, '=')
       associate (choices => condition(i + 1:))
         applies = any([(this % word(condition(:i - 1)) == alternative(choices, n), n = 1, num_alternatives(choices))])
       end associate
       if (applies) return
    end do

  end function applies

  !===================================================================!
  ! Writes the entries as one JSON object to the output: the program's
  ! name and, for each entry, its name, group, kind, default, bounds or
  ! choices, condition and meaning
  !===================================================================!

  subroutine describe(this)

    class(command), intent(in) :: this

    character(len=:), allocatable :: text
    integer                       :: k

    text = '{"program":' // quoted(this % program) // ',"entries":['
    do k = 1, size(this % entries)
       associate (e => this % entries(k))
         if (k > 1) text = text // ','
         text = text // '{"name":' // quoted(e % name) // ',"group":' // quoted(e % group) // &
              & ',"kind":' // quoted(trim(KIND_NAME(e % kind)))
         select case (e % kind)
         case (KIND_CHOICE)
            text = text // ',"default":' // quoted(e % chosen_default) // ',"choices":' // quoted_list(e % choices)
         case (KIND_TEXT)
            text = text // ',"default":' // quoted(e % chosen_default)
         case (KIND_INTEGER)
            text = text // ',"default":' // whole_text(nint(e % default)) // ',"step":' // whole_text(e % step)
         case (KIND_POINTS)
            text = text // ',"default":' // row_list(e, e % default_points) // ',"dimension":' // &
                 & whole_text(size(e % box_low)) // ',"low":' // number_list(e % box_low) // ',"high":' // &
                 & number_list(e % box_high) // ',"least":' // whole_text(e % least) // ',"most":' // &
                 & whole_text(e % most)
            if (allocated(e % column_names)) text = text // ',"columns":' // column_list(e)
         case default
            text = text // ',"default":' // number_text(e % default)
         end select
         if (e % has_low)  text = text // ',"low":'  // number_text(e % low)  // ',"open_low":'  // truth(e % open_low)
         if (e % has_high) text = text // ',"high":' // number_text(e % high) // ',"open_high":' // truth(e % open_high)
         if (len(e % applies) > 0) text = text // ',"applies":' // quoted(e % applies)
         text = text // ',"meaning":' // quoted(e % meaning) // '}'
       end associate
    end do
    text = text // ']}'
    if (this_image() == 1) write(*, '(a)') text

  end subroutine describe

  !===================================================================!
  ! Writes the record of the setup received: each entry that applies
  ! with its value
  !===================================================================!

  subroutine send_setup(this, link)

    class(command) , intent(in)    :: this
    type(downlink) , intent(inout) :: link

    integer :: k

    call link % begin('setup')
    call link % put('program', this % program)
    do k = 1, size(this % entries)
       associate (e => this % entries(k))
         if (.not. this % applies(e % name)) cycle
         select case (e % kind)
         case (KIND_CHOICE, KIND_TEXT)
            call link % put(e % name, e % chosen)
         case (KIND_INTEGER)
            call link % put(e % name, nint(e % value))
         case (KIND_POINTS)
            link % line = link % line // ',' // quoted(e % name) // ':' // row_list(e, e % points)
         case default
            call link % put(e % name, e % value)
         end select
       end associate
    end do
    call link % send()

  end subroutine send_setup

  !===================================================================!
  ! Opens the file of the records, replacing one of the same name
  !===================================================================!

  subroutine link_open(this, path)

    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: path

    integer :: status

    open(newunit=this % unit, file=path, status='replace', action='write', iostat=status)
    if (status /= 0) error stop 'telemetry_link: the records cannot be written to ' // path
    this % opened = .true.

  end subroutine link_open

  !===================================================================!
  ! Begins a record of a kind
  !===================================================================!

  subroutine link_begin(this, kind)

    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: kind

    this % line = '{"record":' // quoted(kind)

  end subroutine link_begin

  subroutine put_number(this, name, value)
    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: name
    real(dp)        , intent(in)    :: value
    this % line = this % line // ',' // quoted(name) // ':' // number_text(value)
  end subroutine put_number

  subroutine put_numbers(this, name, values)
    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: name
    real(dp)        , intent(in)    :: values(:)
    this % line = this % line // ',' // quoted(name) // ':' // number_list(values)
  end subroutine put_numbers

  subroutine put_whole(this, name, value)
    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: name
    integer         , intent(in)    :: value
    this % line = this % line // ',' // quoted(name) // ':' // whole_text(value)
  end subroutine put_whole

  subroutine put_wholes(this, name, values)
    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: name
    integer         , intent(in)    :: values(:)
    integer :: k
    this % line = this % line // ',' // quoted(name) // ':['
    do k = 1, size(values)
       if (k > 1) this % line = this % line // ','
       this % line = this % line // whole_text(values(k))
    end do
    this % line = this % line // ']'
  end subroutine put_wholes

  subroutine put_word(this, name, value)
    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: name, value
    this % line = this % line // ',' // quoted(name) // ':' // quoted(value)
  end subroutine put_word

  subroutine put_words(this, name, values)
    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: name, values(:)
    this % line = this % line // ',' // quoted(name) // ':' // quoted_list(values)
  end subroutine put_words

  subroutine put_points(this, name, values)
    class(downlink) , intent(inout) :: this
    character(len=*), intent(in)    :: name
    real(dp)        , intent(in)    :: values(:,:)
    this % line = this % line // ',' // quoted(name) // ':' // point_list(values)
  end subroutine put_points

  !===================================================================!
  ! Writes the record begun and flushes it, so that a reader of the
  ! file has it at once
  !===================================================================!

  subroutine link_send(this)

    class(downlink), intent(inout) :: this

    if (.not. this % opened) error stop 'telemetry_link: a record is sent before the records are opened'
    write(this % unit, '(a)') this % line // '}'
    flush(this % unit)

  end subroutine link_send

  subroutine link_close(this)
    class(downlink), intent(inout) :: this
    if (this % opened) close(this % unit)
    this % opened = .false.
  end subroutine link_close

  !===================================================================!
  ! The texts of JSON: a number, null where it is not finite; a number
  ! of a reason, short; a whole number; a truth value; a word quoted,
  ! its quotes and backslashes escaped; a list of words
  !===================================================================!

  function number_text(value) result(text)
    real(dp), intent(in)          :: value
    character(len=:), allocatable :: text
    character(len=32)             :: buffer
    if (value /= value .or. abs(value) > huge(value)) then
       text = 'null'
    else
       write(buffer, '(es24.16e3)') value
       text = trim(adjustl(buffer))
    end if
  end function number_text

  function short_text(value) result(text)
    real(dp), intent(in)          :: value
    character(len=:), allocatable :: text
    character(len=32)             :: buffer
    if (value == aint(value) .and. abs(value) < 1.0e9_dp) then
       write(buffer, '(i0)') nint(value)
    else if (abs(value) >= 1.0e100_dp .or. (value /= 0.0_dp .and. abs(value) < 1.0e-99_dp)) then
       ! an exponent of three digits, which es13.6 writes without its E
       write(buffer, '(es14.6e3)') value
    else
       write(buffer, '(es13.6)') value
    end if
    text = trim(adjustl(buffer))
  end function short_text

  function whole_text(value) result(text)
    integer, intent(in)           :: value
    character(len=:), allocatable :: text
    character(len=16)             :: buffer
    write(buffer, '(i0)') value
    text = trim(buffer)
  end function whole_text

  function truth(value) result(text)
    logical, intent(in)           :: value
    character(len=:), allocatable :: text
    text = merge('true ', 'false', value)
    text = trim(text)
  end function truth

  function quoted(word) result(text)
    character(len=*), intent(in)  :: word
    character(len=:), allocatable :: text
    integer :: k
    text = '"'
    do k = 1, len(word)
       if (word(k:k) == '"' .or. word(k:k) == '\') text = text // '\'
       text = text // word(k:k)
    end do
    text = text // '"'
  end function quoted

  function quoted_list(words) result(text)
    character(len=*), intent(in)  :: words(:)
    character(len=:), allocatable :: text
    integer :: k
    text = '['
    do k = 1, size(words)
       if (k > 1) text = text // ','
       text = text // quoted(trim(words(k)))
    end do
    text = text // ']'
  end function quoted_list

  function number_list(values) result(text)
    real(dp), intent(in)          :: values(:)
    character(len=:), allocatable :: text
    integer :: k
    text = '['
    do k = 1, size(values)
       if (k > 1) text = text // ','
       text = text // number_text(values(k))
    end do
    text = text // ']'
  end function number_list

  function point_list(values) result(text)
    real(dp), intent(in)          :: values(:,:)
    character(len=:), allocatable :: text
    integer :: k
    text = '['
    do k = 1, size(values, 2)
       if (k > 1) text = text // ','
       text = text // number_list(values(:, k))
    end do
    text = text // ']'
  end function point_list

  ! the rows of an entry of points: a point a list of its numbers, in a
  ! table a choice by its word and a whole number without a point
  function row_list(e, values) result(text)
    type(entry), intent(in)       :: e
    real(dp)   , intent(in)       :: values(:,:)
    character(len=:), allocatable :: text
    integer :: k, c
    if (.not. allocated(e % column_names)) then
       text = point_list(values)
       return
    end if
    text = '['
    do k = 1, size(values, 2)
       if (k > 1) text = text // ','
       text = text // '['
       do c = 1, size(values, 1)
          if (c > 1) text = text // ','
          if (is_choice(e, c)) then
             text = text // quoted(alternative(trim(e % column_choices(c)), nint(values(c, k))))
          else if (is_whole(e, c)) then
             text = text // whole_text(nint(values(c, k)))
          else
             text = text // number_text(values(c, k))
          end if
       end do
       text = text // ']'
    end do
    text = text // ']'
  end function row_list

  ! the columns of a table: the name of each, its kind, and its choices
  function column_list(e) result(text)
    type(entry), intent(in)       :: e
    character(len=:), allocatable :: text
    character(len=32), allocatable :: alternatives(:)
    integer :: c, n
    text = '['
    do c = 1, size(e % column_names)
       if (c > 1) text = text // ','
       text = text // '{"name":' // quoted(trim(e % column_names(c)))
       if (is_choice(e, c)) then
          alternatives = [character(len=32) :: (alternative(trim(e % column_choices(c)), n), &
               & n = 1, num_alternatives(trim(e % column_choices(c))))]
          text = text // ',"kind":"choice","choices":' // quoted_list(alternatives) // '}'
       else
          text = text // ',"kind":' // quoted(trim(merge('integer', 'real   ', is_whole(e, c)))) // '}'
       end if
    end do
    text = text // ']'
  end function column_list

  ! whether column c of an entry is a choice of words
  logical function is_choice(e, c)
    type(entry), intent(in) :: e
    integer    , intent(in) :: c
    is_choice = .false.
    if (allocated(e % column_choices)) is_choice = len_trim(e % column_choices(c)) > 0
  end function is_choice

  ! whether column c of an entry is a whole number
  logical function is_whole(e, c)
    type(entry), intent(in) :: e
    integer    , intent(in) :: c
    is_whole = .false.
    if (allocated(e % column_whole)) is_whole = e % column_whole(c)
  end function is_whole

  ! a text without one pair of enclosing quotes, ' or "
  function unquoted(text) result(bare)
    character(len=*), intent(in)  :: text
    character(len=:), allocatable :: bare
    integer :: n
    n    = len(text)
    bare = text
    if (n < 2) return
    if ((text(1:1) == '"' .or. text(1:1) == "'") .and. text(n:n) == text(1:1)) bare = text(2:n - 1)
  end function unquoted

  function choice_list(words) result(text)
    character(len=*), intent(in)  :: words(:)
    character(len=:), allocatable :: text
    integer :: k
    text = ''
    do k = 1, size(words)
       if (k > 1) text = text // ', '
       text = text // trim(words(k))
    end do
  end function choice_list

end module telemetry_link
