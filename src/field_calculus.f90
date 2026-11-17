!=====================================================================!
! Module that states level 5 of the new tower, the field calculus.
!
! The level defines one concept: what values are defined on a domain. A
! field is a function over one finite domain,
!
!      f : A -> V         or        f : S -> V,   S c--> A
!
! and that domain is named by a set graph: one identity, never a union,
! never a side flag (AGENTS.md 20, CALCULATOR.md 12). A field needs a
! domain; it does not need a graph container.
!
! What a field stores, and what it requires. Identity and a frozen
! count, and nothing else about the domain:
!
!      domain()        which set: a set graph, by value
!      num_entries()   how many: the count taken at construction
!
! Those are the only two queries every field caller makes, and neither
! is a query about membership, so neither needs a map. A caller that
! requires which members belong, where a member is positioned, or what
! the domain is called reads the set map, the inclusion map or the
! label map: explicitly, with those maps in scope, at the call site.
!
! The count is frozen because it always was: a field has stored a copy
! of its domain since the first version, so num_entries never tracked
! later mutation of the caller's set. Storing the integer states
! explicitly what copying implied, and stops N fields on one domain
! from storing N copies of its extension.
!
! This module is the relocated field ontology: the one abstract field
! and its value-kind constants. They came from the old grammar, which
! re-exported them for a period and was emptied and deleted in PR2;
! every consumer now imports from here, which is where they are
! defined. One abstract field, one concrete field (field_stored),
! before and after the move.
!
! The shape invariant, now that the domain is mathematically real:
!
!      stored scalars  =  domain % num_members() * num_components()
!
! with the established interleaving
!
!      position = (domain_local_position - 1) * num_components + component
!
! Values are addressed by the domain's local position, never by raw
! member value: a field on the subset declared { d a b } stores d's
! value first, whatever integer d is.
!
!      the subset { d a b }, two components per member
!
!      position     1     2     3     4     5     6
!      value        d_1   d_2   a_1   a_2   b_1   b_2
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module field_calculus

  use util_precision, only : dp
  use graph_fractal , only : graph

  implicit none

  private

  public :: field
  public :: functional
  public :: FIELD_INTEGER, FIELD_REAL, FIELD_COMPLEX
  public :: FIELD_LOGICAL, FIELD_CHARACTER, FIELD_NONE
  public :: ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE

  ! The five value kinds: one absorbed axis
  integer, parameter :: FIELD_INTEGER   = 1
  integer, parameter :: FIELD_REAL      = 2
  integer, parameter :: FIELD_COMPLEX   = 3
  ! A field that has never been set stores no kind. The absence is a
  ! member of the enumeration, not a default substituted for one.
  integer, parameter :: FIELD_NONE      = 0
  integer, parameter :: FIELD_LOGICAL   = 4
  integer, parameter :: FIELD_CHARACTER = 5

  ! The two additivities: whether a quantity adds when its entry is
  ! shared among several holders. An intensive quantity is the same on
  ! every holder, a state or a temperature; an extensive quantity
  ! divides among them and adds back, a mass, a load or a residual's
  ! contribution. Every transfer reads it to choose between copying
  ! and splitting, and between the weighted mean and the sum.
  integer, parameter :: ADDITIVITY_INTENSIVE = 1
  integer, parameter :: ADDITIVITY_EXTENSIVE = 2

  !-------------------------------------------------------------------!
  ! Type that models the abstract field: identity, domain, shape, and
  ! the plain-vector adapters, read once, compute in arrays, write back
  ! once. num_entries is the construction snapshot, not a query.
  !
  !      label, unit_name    what it is called, and in what unit
  !      additive            whether it is intensive or extensive
  !      graph               which set its values are defined on
  !      ne, nc              how many entries, how many components each
  !      values              ne * nc values of one kind
  !-------------------------------------------------------------------!

  type, abstract :: field

     ! The values, stored once for every field in the tower: one kind at
     ! a time, of whichever kind was last set, in the order the domain
     ! lists its members with the components of one member adjacent.
     ! Only this module reads or writes them.
     class(*), allocatable, private :: values(:)

     ! The description, stored once for every field in the tower: the
     ! field's name, the unit of its values, which set they are defined
     ! on and how many entries that set had at construction, and how
     ! many components each entry contains. A concretion states all of
     ! it through describe, once.
     character(len=:), allocatable, private :: label
     character(len=:), allocatable, private :: unit_name
     integer                      , private :: additive = ADDITIVITY_INTENSIVE
     type(graph)                  , private :: graph
     integer                      , private :: ne = 0
     integer                      , private :: nc = 1

   contains

     ! The description
     procedure :: name           => field_name
     procedure :: units          => field_units
     procedure :: additivity     => field_additivity
     procedure :: domain         => field_domain
     procedure :: defined_on     => field_defined_on
     procedure :: inner_product  => field_inner_product
     procedure :: num_components => field_num_components
     procedure :: num_entries    => field_num_entries
     procedure :: value_kind     => field_value_kind
     procedure :: describe

     ! The ten adapters, a getter and a setter of each kind, read once,
     ! compute in arrays, write back once; and real_values, the stored
     ! reals without a copy. A getter of the wrong kind returns a
     ! zero-length array; any setter replaces the values and the kind
     ! together, and must fill the domain exactly.
     procedure :: integer_vector       => field_integer_vector
     procedure :: set_integer_vector   => field_set_integer_vector
     procedure :: real_vector          => field_real_vector
     procedure :: real_values          => field_real_values
     procedure :: set_real_vector      => field_set_real_vector
     procedure :: complex_vector       => field_complex_vector
     procedure :: set_complex_vector   => field_set_complex_vector
     procedure :: logical_vector       => field_logical_vector
     procedure :: set_logical_vector   => field_set_logical_vector
     procedure :: character_vector     => field_character_vector
     procedure :: set_character_vector => field_set_character_vector
     procedure, private :: store

     !----------------------------------------------------------------!
     ! Places this value at a location of the same type. Intrinsic
     ! assignment to a polymorphic location is barred unless that
     ! location is allocatable, and an element of an array never is.
     ! So a caller with an array of class(field) locations cannot fill
     ! one without naming a type. A concretion names the type once,
     ! here, and no caller needs to name it. A location of any other
     ! type is an error and stops the program with a message.
     !----------------------------------------------------------------!

     procedure(field_assign_in_interface), deferred :: assign_in

  end type field

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for placing a field at a location of its own type
     !----------------------------------------------------------------!

     subroutine field_assign_in_interface(this, location)
       import :: field
       class(field), intent(in)    :: this
       class(field), intent(inout) :: location
     end subroutine field_assign_in_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models a functional: the field at domain size one, a
  ! single value with the whole inherited interface. The type exists
  ! so an argument may require the one-entry case at compile time: a
  ! reduction returns a functional, not a field of size one. The
  ! invariant num_entries() == 1 is checked by the test suite, because
  ! the type system cannot state it.
  !-------------------------------------------------------------------!

  type, abstract, extends(field) :: functional

   contains

     !----------------------------------------------------------------!
     ! The invariant of the type, stated here rather than stored: a
     ! functional is one entry of one component, however it was
     ! allocated.
     !----------------------------------------------------------------!

     procedure :: num_components => functional_one
     procedure :: num_entries    => functional_one

     !----------------------------------------------------------------!
     ! The scalar adapters: the vector adapters at length one, since a
     ! one-entry field and a scalar are the same value. Written here
     ! once for every functional, through the vector adapters only: no
     ! storage is defined at this level.
     !----------------------------------------------------------------!

     procedure :: integer_value       => functional_integer_value
     procedure :: set_integer_value   => functional_set_integer_value
     procedure :: real_value          => functional_real_value
     procedure :: set_real_value      => functional_set_real_value
     procedure :: complex_value       => functional_complex_value
     procedure :: set_complex_value   => functional_set_complex_value
     procedure :: logical_value       => functional_logical_value
     procedure :: set_logical_value   => functional_set_logical_value
     procedure :: character_value     => functional_character_value
     procedure :: set_character_value => functional_set_character_value

  end type functional

contains

  !===================================================================!
  ! Describes the field, once, from a concretion's constructor. An
  ! undeclared domain, or a negative entry count, stops the program.
  !===================================================================!

  subroutine describe(this, label, domain, num_entries, num_components, unit_name, &
       & additivity)

    class(field)    , intent(inout)        :: this
    character(len=*), intent(in)           :: label
    type(graph)     , intent(in)           :: domain
    integer         , intent(in)           :: num_entries
    integer         , intent(in), optional :: num_components
    character(len=*), intent(in), optional :: unit_name
    integer         , intent(in), optional :: additivity

    character(len=150) :: message

    if (.not. domain % same_as(domain)) then
       error stop 'field: describe requires a declared domain, but this domain is not &
            &self-identical (undeclared)'
    end if
    if (num_entries < 0) then
       write(message,'(a,i0)') 'field: describe requires a non-negative entry count; &
            &num_entries = ', num_entries
       error stop trim(message)
    end if

    this % label = label
    this % graph = domain
    this % ne    = num_entries
    this % nc    = 1
    if (present(num_components)) this % nc = num_components
    this % unit_name = '-'
    if (present(unit_name)) this % unit_name = unit_name

    ! Intensive unless stated, the additivity of a state
    this % additive = ADDITIVITY_INTENSIVE
    if (present(additivity)) this % additive = additivity
    if (this % additive /= ADDITIVITY_INTENSIVE .and. this % additive /= ADDITIVITY_EXTENSIVE) then
       error stop 'field: describe requires the additivity ADDITIVITY_INTENSIVE or ADDITIVITY_EXTENSIVE'
    end if

  end subroutine describe

  !===================================================================!
  ! Returns the field's name: an empty name when no label was given
  !===================================================================!

  pure function field_name(this) result(name)

    class(field)    , intent(in)  :: this
    character(len=:), allocatable :: name

    name = ''
    if (allocated(this % label)) name = this % label

  end function field_name

  !===================================================================!
  ! Returns the unit of the field's values: a dash when no unit was
  ! given
  !===================================================================!

  pure function field_units(this) result(units)

    class(field)    , intent(in)  :: this
    character(len=:), allocatable :: units

    units = '-'
    if (allocated(this % unit_name)) units = this % unit_name

  end function field_units

  !===================================================================!
  ! Returns the field's additivity: ADDITIVITY_INTENSIVE, the same on
  ! every holder of an entry, or ADDITIVITY_EXTENSIVE, divided among
  ! them and added back
  !===================================================================!

  pure integer function field_additivity(this) result(additivity)

    class(field), intent(in) :: this

    additivity = this % additive

  end function field_additivity

  !===================================================================!
  ! Returns which set the values are defined on, by value: a copy of a
  ! set graph stores its token, so the result is the domain, same_as
  ! decides, and no reference is returned. The counts were frozen at
  ! construction.
  !===================================================================!

  type(graph) function field_domain(this) result(domain)

    class(field), intent(in) :: this

    domain = this % graph

  end function field_domain

  !===================================================================!
  ! Returns the number of components of each entry
  !===================================================================!

  pure integer function field_num_components(this)

    class(field), intent(in) :: this

    field_num_components = this % nc

  end function field_num_components

  !===================================================================!
  ! Returns the number of entries, as counted at construction
  !===================================================================!

  pure integer function field_num_entries(this)

    class(field), intent(in) :: this

    field_num_entries = this % ne

  end function field_num_entries

  !===================================================================!
  ! Returns whether this field is defined on that domain: the same set
  ! by identity, never by extent. Every check that a state, a history
  ! state, a direction, a right-hand side or an action's result is
  ! defined on the domain a calculation expects evaluates this one
  ! predicate; what is rejected, and why, is stated at the call site.
  !===================================================================!

  logical function field_defined_on(this, domain) result(defined)

    class(field), intent(in) :: this
    type(graph) , intent(in) :: domain

    defined = this % graph % same_as(domain)

  end function field_defined_on

  !===================================================================!
  ! Returns the inner product sum_i this(i) other(i): the reduction
  ! dot_product performs on real arrays, taken here over two fields,
  ! two graphs with values. Fields on different domains, or of a kind
  ! other than real, stop the program rather than pair mismatched or
  ! non-numeric values as a silent zero.
  !===================================================================!

  real(dp) function field_inner_product(this, other) result(prod)

    class(field), intent(in) :: this
    class(field), intent(in) :: other

    real(dp), allocatable :: u(:), v(:)
    character(len=150)    :: message

    if (.not. this % defined_on(other % domain())) then
       error stop 'field: field_inner_product requires fields on the same domain, but this &
            &field and other are defined on different domains'
    end if
    if (this % value_kind() /= FIELD_REAL .or. other % value_kind() /= FIELD_REAL) then
       write(message,'(a,i0,a,i0)') 'field: field_inner_product requires real-valued fields; &
            &this % value_kind() = ', this % value_kind(), ', other % value_kind() = ', &
            & other % value_kind()
       error stop trim(message)
    end if

    call this  % real_vector(u)
    call other % real_vector(v)
    prod = dot_product(u, v)

  end function field_inner_product

  !===================================================================!
  ! Returns the kind stored, read from the values themselves. A field
  ! that stores nothing yet reads as FIELD_NONE.
  !===================================================================!

  pure integer function field_value_kind(this) result(kind)

    class(field), intent(in) :: this

    kind = FIELD_NONE
    if (.not. allocated(this % values)) return

    kind = FIELD_REAL

    select type (stored => this % values)
    type is (integer)
       kind = FIELD_INTEGER
    type is (real(dp))
       kind = FIELD_REAL
    type is (complex(dp))
       kind = FIELD_COMPLEX
    type is (logical)
       kind = FIELD_LOGICAL
    type is (character(len=*))
       kind = FIELD_CHARACTER
    end select

  end function field_value_kind

  !===================================================================!
  ! Stores the values: the one setter behind the five. The values must
  ! fill the domain exactly, num_entries times num_components, or the
  ! program stops; they replace whatever kind was stored.
  !===================================================================!

  pure subroutine store(this, values)

    class(field), intent(inout) :: this
    class(*)    , intent(in)    :: values(:)

    if (size(values) /= this % num_entries() * this % num_components()) then
       error stop 'field: store requires the values to fill num_entries * num_components &
            &exactly, but the supplied vector does not'
    end if

    ! A store of the same kind and length is written in place: the
    ! deallocate-allocate pair performs two allocator operations, and a
    ! polymorphic copy moves the values one at a time through the
    ! type's own copy
    if (allocated(this % values)) then
       if (size(this % values) == size(values)) then
          select type (stored => this % values)
          type is (real(dp))
             select type (values)
             type is (real(dp))
                stored = values
                return
             end select
          type is (integer)
             select type (values)
             type is (integer)
                stored = values
                return
             end select
          type is (complex(dp))
             select type (values)
             type is (complex(dp))
                stored = values
                return
             end select
          type is (logical)
             select type (values)
             type is (logical)
                stored = values
                return
             end select
          end select
       end if
       deallocate(this % values)
    end if

    ! gfortran gives a copy of no values no dynamic type, and the
    ! field then reads as real; mold gives the copy the type of the
    ! values
    if (size(values) == 0) then
       allocate(this % values(0), mold=values)
    else
       allocate(this % values, source=values)
    end if

  end subroutine store

  !===================================================================!
  ! Returns the integer values, or none. The adapters come one pair per
  ! kind. A getter of another kind returns a zero-length array: no
  ! conversion, no inference, and a pure procedure has no error path,
  ! so the zero length is the indicator.
  !
  !      stored kind      integer_vector    real_vector    ...
  !      integer          the values        size 0
  !      real             size 0            the values
  !===================================================================!

  pure subroutine field_integer_vector(this, values)

    class(field)        , intent(in)  :: this
    integer, allocatable, intent(out) :: values(:)

    if (allocated(this % values)) then
       select type (stored => this % values)
       type is (integer)
          values = stored
          return
       end select
    end if
    allocate(values(0))

  end subroutine field_integer_vector

  !===================================================================!
  ! Sets the integer values
  !===================================================================!

  pure subroutine field_set_integer_vector(this, values)

    class(field), intent(inout) :: this
    integer     , intent(in)    :: values(:)

    call this % store(values)

  end subroutine field_set_integer_vector

  !===================================================================!
  ! Returns the stored reals themselves, without a copy. A field of
  ! another kind returns null, which is the same indicator the
  ! zero-length getter gives. The result points into the field, so it
  ! is valid only while the field is unchanged.
  !===================================================================!

  function field_real_values(this) result(stored_values)

    class(field), intent(in), target :: this
    real(dp)    , pointer            :: stored_values(:)

    stored_values => null()
    if (allocated(this % values)) then
       select type (stored => this % values)
       type is (real(dp))
          stored_values => stored
       end select
    end if

  end function field_real_values

  !===================================================================!
  ! Returns the real values, or none
  !===================================================================!

  pure subroutine field_real_vector(this, values)

    class(field)         , intent(in)  :: this
    real(dp), allocatable, intent(out) :: values(:)

    if (allocated(this % values)) then
       select type (stored => this % values)
       type is (real(dp))
          values = stored
          return
       end select
    end if
    allocate(values(0))

  end subroutine field_real_vector

  !===================================================================!
  ! Sets the real values
  !===================================================================!

  pure subroutine field_set_real_vector(this, values)

    class(field), intent(inout) :: this
    real(dp)    , intent(in)    :: values(:)

    call this % store(values)

  end subroutine field_set_real_vector

  !===================================================================!
  ! Returns the complex values, or none
  !===================================================================!

  pure subroutine field_complex_vector(this, values)

    class(field)            , intent(in)  :: this
    complex(dp), allocatable, intent(out) :: values(:)

    if (allocated(this % values)) then
       select type (stored => this % values)
       type is (complex(dp))
          values = stored
          return
       end select
    end if
    allocate(values(0))

  end subroutine field_complex_vector

  !===================================================================!
  ! Sets the complex values
  !===================================================================!

  pure subroutine field_set_complex_vector(this, values)

    class(field), intent(inout) :: this
    complex(dp) , intent(in)    :: values(:)

    call this % store(values)

  end subroutine field_set_complex_vector

  !===================================================================!
  ! Returns the logical values, or none
  !===================================================================!

  pure subroutine field_logical_vector(this, values)

    class(field)        , intent(in)  :: this
    logical, allocatable, intent(out) :: values(:)

    if (allocated(this % values)) then
       select type (stored => this % values)
       type is (logical)
          values = stored
          return
       end select
    end if
    allocate(values(0))

  end subroutine field_logical_vector

  !===================================================================!
  ! Sets the logical values
  !===================================================================!

  pure subroutine field_set_logical_vector(this, values)

    class(field), intent(inout) :: this
    logical     , intent(in)    :: values(:)

    call this % store(values)

  end subroutine field_set_logical_vector

  !===================================================================!
  ! Returns the character values, or none
  !===================================================================!

  pure subroutine field_character_vector(this, values)

    class(field)                 , intent(in)  :: this
    character(len=:), allocatable, intent(out) :: values(:)

    if (allocated(this % values)) then
       select type (stored => this % values)
       type is (character(len=*))
          values = stored
          return
       end select
    end if
    allocate(character(len=1) :: values(0))

  end subroutine field_character_vector

  !===================================================================!
  ! Sets the character values
  !===================================================================!

  pure subroutine field_set_character_vector(this, values)

    class(field)    , intent(inout) :: this
    character(len=*), intent(in)    :: values(:)

    call this % store(values)

  end subroutine field_set_character_vector

  !===================================================================!
  ! Returns one: a functional's entries and components
  !===================================================================!

  pure integer function functional_one(this)

    class(functional), intent(in) :: this

    associate (u1 => this); end associate
    functional_one = 1

  end function functional_one

  !===================================================================!
  ! Returns the integer value, or zero. The scalar adapters of a
  ! functional: a getter reads the vector adapter of its kind and takes
  ! the one entry; when the functional stores another kind the adapter
  ! returns zero-length and the getter returns the zero of the
  ! requested kind. A setter passes the one value to the vector
  ! adapter, which replaces the value and the kind.
  !===================================================================!

  pure subroutine functional_integer_value(this, value)

    class(functional), intent(in)  :: this
    integer          , intent(out) :: value

    integer, allocatable :: t(:)

    call this % integer_vector(t)
    value = 0
    if (size(t) >= 1) value = t(1)

  end subroutine functional_integer_value

  !===================================================================!
  ! Sets the integer value
  !===================================================================!

  pure subroutine functional_set_integer_value(this, value)

    class(functional), intent(inout) :: this
    integer          , intent(in)    :: value

    call this % set_integer_vector([value])

  end subroutine functional_set_integer_value

  !===================================================================!
  ! Returns the real value, or zero
  !===================================================================!

  pure subroutine functional_real_value(this, value)

    class(functional), intent(in)  :: this
    real(dp)         , intent(out) :: value

    real(dp), allocatable :: t(:)

    call this % real_vector(t)
    value = 0.0_dp
    if (size(t) >= 1) value = t(1)

  end subroutine functional_real_value

  !===================================================================!
  ! Sets the real value
  !===================================================================!

  pure subroutine functional_set_real_value(this, value)

    class(functional), intent(inout) :: this
    real(dp)         , intent(in)    :: value

    call this % set_real_vector([value])

  end subroutine functional_set_real_value

  !===================================================================!
  ! Returns the complex value, or zero
  !===================================================================!

  pure subroutine functional_complex_value(this, value)

    class(functional), intent(in)  :: this
    complex(dp)      , intent(out) :: value

    complex(dp), allocatable :: t(:)

    call this % complex_vector(t)
    value = (0.0_dp, 0.0_dp)
    if (size(t) >= 1) value = t(1)

  end subroutine functional_complex_value

  !===================================================================!
  ! Sets the complex value
  !===================================================================!

  pure subroutine functional_set_complex_value(this, value)

    class(functional), intent(inout) :: this
    complex(dp)      , intent(in)    :: value

    call this % set_complex_vector([value])

  end subroutine functional_set_complex_value

  !===================================================================!
  ! Returns the logical value, or false
  !===================================================================!

  pure subroutine functional_logical_value(this, value)

    class(functional), intent(in)  :: this
    logical          , intent(out) :: value

    logical, allocatable :: t(:)

    call this % logical_vector(t)
    value = .false.
    if (size(t) >= 1) value = t(1)

  end subroutine functional_logical_value

  !===================================================================!
  ! Sets the logical value
  !===================================================================!

  pure subroutine functional_set_logical_value(this, value)

    class(functional), intent(inout) :: this
    logical          , intent(in)    :: value

    call this % set_logical_vector([value])

  end subroutine functional_set_logical_value

  !===================================================================!
  ! Returns the character value, or the empty string
  !===================================================================!

  pure subroutine functional_character_value(this, value)

    class(functional)            , intent(in)  :: this
    character(len=:), allocatable, intent(out) :: value

    character(len=:), allocatable :: t(:)

    call this % character_vector(t)
    value = ''
    if (size(t) >= 1) value = t(1)

  end subroutine functional_character_value

  !===================================================================!
  ! Sets the character value
  !===================================================================!

  pure subroutine functional_set_character_value(this, value)

    class(functional), intent(inout) :: this
    character(len=*) , intent(in)    :: value

    call this % set_character_vector([value])

  end subroutine functional_set_character_value

end module field_calculus
