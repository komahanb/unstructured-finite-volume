!=====================================================================!
! Module that writes the printed forms of a residual and of a
! Lagrangian. Every equation of every condition, and the objective of a
! Lagrangian, is a summand of one expression_view, and that view is
! written in each of its forms: the tree, the diagram, the brackets,
! the digraph and the formula, each summand on a line of its own. A
! Lagrangian is the sum of its summands, each equation times the
! component of its multiplier; a residual is the list of its
! equations, a vector, joined by commas.
!
!      L = integral over the time factor of (u*u + dt(u)**2)/2.0
!        + lambda_omega*(dt(dt(u)) - nu*(1.0 - u*u)*dt(u) + u)
!        + lambda_ic(1)*(u - 2.0)
!      the state: u
!
!      R = [ dt(dt(u)) - nu*(1.0 - u*u)*dt(u) + u
!          , u - 2.0
!          , dt(u) ]
!      the state: u
!      read by no law: lambda
!
!   L: summand 1           the objective
!      summand 2 ... n     each equation of each condition, in the
!                          order of the conditions, times its
!                          multiplier's component
!   R: entry 1 ... n       each equation of each condition, in order
!
! The formula ends with the state, the unknowns the laws read, which
! minimizing returns (unknowns in operation_lagrangian), and, where its
! manifold declares any that no law reads, those: an unknown of
! another residual, as lambda above, or a state whose law is missing.
!
! An unknown is written by the name its manifold declares, with the
! component's number for an unknown of several components; a design
! coordinate by its name; a multiplier by its name, with the number of
! the equation it pairs for a condition of several equations. An
! inequality is written as its pairing, the sign of its multiplier not
! written.
!
! tree(M_h) prints the discrete minimizer M_h paired with a discrete
! Lagrangian: the march over the blocks, and the minimizer of a block
! with its inner minimizers (operation_minimization).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module view_residual

  use util_precision        , only : dp
  use token_identity        , only : token
  use operation_field       , only : continuous_field
  use operation_field       , only : WHOLE, TIME_FACE, TIME_FACTOR, SPACE_FACTOR, DESIGN_FACTOR
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian
  use operation_pairing     , only : residual_term
  use operation_minimization, only : discrete_minimizer
  use view_expression       , only : expression_view, operator(+), operator(*)

  implicit none

  private

  public :: formula, tree, diagram, brackets, digraph

  interface formula
     module procedure residual_formula, lagrangian_formula
  end interface formula

  interface tree
     module procedure residual_tree, lagrangian_tree, minimizer_tree
  end interface tree

  interface diagram
     module procedure residual_diagram, lagrangian_diagram
  end interface diagram

  interface brackets
     module procedure residual_brackets, lagrangian_brackets
  end interface brackets

  interface digraph
     module procedure residual_digraph, lagrangian_digraph
  end interface digraph

  ! The length of a written name: a manifold's name of 32 characters
  ! and the number of its component
  integer, parameter :: MAX_LABEL = 44

contains

  !===================================================================!
  ! Returns the formula of a residual, R = [ and then one equation a
  ! line, each after the first preceded by a comma, and ], then its
  ! state (state_lines)
  !===================================================================!

  function residual_formula(R) result(text)

    class(continuous_residual), intent(in)  :: R
    character(len=:)          , allocatable :: text

    type(expression_view), allocatable :: s(:)
    integer                            :: k

    s    = summands(R % term)
    text = 'R = [ '
    do k = 1, size(s)
       if (k > 1) text = text // new_line('a') // '    , '
       text = text // s(k) % formula()
    end do
    text = text // ' ]' // state_lines(R % unknowns(read=.true.), R % unknowns(read=.false.))

  end function residual_formula

  !===================================================================!
  ! Returns the formula of a Lagrangian, L = and then one summand a
  ! line, each after the first preceded by +, then its state
  ! (state_lines)
  !===================================================================!

  function lagrangian_formula(L) result(text)

    class(continuous_lagrangian), intent(in)  :: L
    character(len=:)            , allocatable :: text

    type(expression_view), allocatable :: s(:)
    integer                            :: k

    s    = lagrangian_summands(L)
    text = 'L = '
    do k = 1, size(s)
       if (k > 1) text = text // new_line('a') // '  + '
       text = text // s(k) % formula()
    end do
    text = text // state_lines(L % unknowns(read=.true.), L % unknowns(read=.false.))

  end function lagrangian_formula

  !===================================================================!
  ! Returns the lines that end a formula: the state, and, where any,
  ! the unknowns no law reads, each a list joined by commas
  !===================================================================!

  function state_lines(read, unread) result(text)

    character(len=*), intent(in)  :: read(:), unread(:)
    character(len=:), allocatable :: text

    text = new_line('a') // 'the state: ' // listed(read)
    if (size(unread) > 0) text = text // new_line('a') // 'read by no law: ' // listed(unread)

  contains

    function listed(names) result(list)

      character(len=*), intent(in)  :: names(:)
      character(len=:), allocatable :: list

      integer :: k

      list = 'none'
      if (size(names) > 0) list = trim(names(1))
      do k = 2, size(names)
         list = list // ', ' // trim(names(k))
      end do

    end function listed

  end function state_lines

  !===================================================================!
  ! Returns the tree of a residual's view
  !===================================================================!

  function residual_tree(R) result(text)

    class(continuous_residual), intent(in)  :: R
    character(len=:)          , allocatable :: text

    type(expression_view) :: view

    view = residual_view(R)
    text = view % tree()

  end function residual_tree

  !===================================================================!
  ! Returns the tree of a Lagrangian's view
  !===================================================================!

  function lagrangian_tree(L) result(text)

    class(continuous_lagrangian), intent(in)  :: L
    character(len=:)            , allocatable :: text

    type(expression_view) :: view

    view = lagrangian_view(L)
    text = view % tree()

  end function lagrangian_tree

  !===================================================================!
  ! Returns the tree of a discrete minimizer
  !===================================================================!

  function minimizer_tree(M_h) result(text)

    type(discrete_minimizer), intent(in)  :: M_h
    character(len=:)        , allocatable :: text

    text = M_h % tree()

  end function minimizer_tree

  !===================================================================!
  ! Returns the diagram of a residual's view
  !===================================================================!

  function residual_diagram(R) result(text)

    class(continuous_residual), intent(in)  :: R
    character(len=:)          , allocatable :: text

    type(expression_view) :: view

    view = residual_view(R)
    text = view % diagram()

  end function residual_diagram

  !===================================================================!
  ! Returns the diagram of a Lagrangian's view
  !===================================================================!

  function lagrangian_diagram(L) result(text)

    class(continuous_lagrangian), intent(in)  :: L
    character(len=:)            , allocatable :: text

    type(expression_view) :: view

    view = lagrangian_view(L)
    text = view % diagram()

  end function lagrangian_diagram

  !===================================================================!
  ! Returns the brackets of a residual's view
  !===================================================================!

  function residual_brackets(R) result(text)

    class(continuous_residual), intent(in)  :: R
    character(len=:)          , allocatable :: text

    type(expression_view) :: view

    view = residual_view(R)
    text = view % brackets()

  end function residual_brackets

  !===================================================================!
  ! Returns the brackets of a Lagrangian's view
  !===================================================================!

  function lagrangian_brackets(L) result(text)

    class(continuous_lagrangian), intent(in)  :: L
    character(len=:)            , allocatable :: text

    type(expression_view) :: view

    view = lagrangian_view(L)
    text = view % brackets()

  end function lagrangian_brackets

  !===================================================================!
  ! Returns the digraph of a residual's view
  !===================================================================!

  function residual_digraph(R) result(text)

    class(continuous_residual), intent(in)  :: R
    character(len=:)          , allocatable :: text

    type(expression_view) :: view

    view = residual_view(R)
    text = view % digraph()

  end function residual_digraph

  !===================================================================!
  ! Returns the digraph of a Lagrangian's view
  !===================================================================!

  function lagrangian_digraph(L) result(text)

    class(continuous_lagrangian), intent(in)  :: L
    character(len=:)            , allocatable :: text

    type(expression_view) :: view

    view = lagrangian_view(L)
    text = view % digraph()

  end function lagrangian_digraph

  !===================================================================!
  ! Returns the view of a residual: its equations in their order, a
  ! list joined by commas
  !===================================================================!

  function residual_view(R) result(view)

    class(continuous_residual), intent(in) :: R
    type(expression_view)                  :: view

    type(expression_view), allocatable :: s(:)
    integer                            :: k

    s    = summands(R % term)
    view = s(1)
    do k = 2, size(s)
       view = expression_view(',', view, s(k))
    end do

  end function residual_view

  !===================================================================!
  ! Returns the view of a Lagrangian: the sum of its summands, in their
  ! order
  !===================================================================!

  function lagrangian_view(L) result(view)

    class(continuous_lagrangian), intent(in) :: L
    type(expression_view)                    :: view

    type(expression_view), allocatable :: s(:)
    integer                            :: k

    s    = lagrangian_summands(L)
    view = s(1)
    do k = 2, size(s)
       view = view + s(k)
    end do

  end function lagrangian_view

  !===================================================================!
  ! Returns the summands of a Lagrangian: the objective, then each
  ! equation of each condition times the component of its multiplier
  !===================================================================!

  function lagrangian_summands(L) result(s)

    class(continuous_lagrangian), intent(in)  :: L
    type(expression_view)       , allocatable :: s(:)

    character(len=MAX_LABEL), allocatable :: unknowns(:), designs(:)
    type(residual_term)     , allocatable :: laws(:)
    type(continuous_field)  , allocatable :: multipliers(:)
    integer                               :: k

    laws        = [(L % pair(k) % integrand % law, k = 1, size(L % pair))]
    multipliers = [(L % pair(k) % integrand % multiplier, k = 1, size(L % pair))]
    allocate(s(0))
    if (allocated(L % objective)) then
       call names_of(laws, most_unknowns(laws, L % objective % on), unknowns, designs)
       s = [s, field_view(L % objective, unknowns, designs)]
    end if
    s = [s, summands(laws, multipliers)]

  end function lagrangian_summands

  !===================================================================!
  ! Returns each equation of each condition in the order of the
  ! conditions, times the component of the condition's multiplier
  ! where multipliers are given, one per condition: the pairings of a
  ! Lagrangian. The names of a condition's unknowns are formed once and
  ! read by each equation that names them.
  !===================================================================!

  function summands(term, multiplier) result(s)

    type(residual_term)   , intent(in)           :: term(:)
    type(continuous_field), intent(in), optional :: multiplier(:)
    type(expression_view) , allocatable          :: s(:)

    character(len=MAX_LABEL), allocatable :: unknowns(:), designs(:)
    integer                               :: k, i, j, most, named

    allocate(s(sum([(size(term(k) % equation), k = 1, size(term))])))
    named = -1
    j     = 0
    do k = 1, size(term)
       associate (t => term(k))
         do i = 1, size(t % equation)
            most = most_unknowns(term, t % equation(i) % on)
            if (most /= named) then
               call names_of(term, most, unknowns, designs)
               named = most
            end if
            j = j + 1
            s(j) = field_view(t % equation(i), unknowns, designs)
            if (present(multiplier)) s(j) = expression_view(component_name(multiplier(k) % name, i, &
                 & size(t % equation))) * s(j)
         end do
       end associate
    end do

  end function summands

  !===================================================================!
  ! Returns the view of a field: its components, separated by commas;
  ! the integral over the region added to them; and, for an integral,
  ! the factor it is taken over, or for a smooth maximum the factor and
  ! the weight, written before them:
  !
  !   c1, c2, c3  +  integral over the space factor of g
  !   integral over the time factor of ( ... )
  !   smooth maximum of weight 100 over the manifold of ( ... )
  !===================================================================!

  function field_view(f, unknowns, designs) result(view)

    type(continuous_field), intent(in) :: f
    character(len=*)      , intent(in) :: unknowns(:), designs(:)
    type(expression_view)              :: view

    character(len=32) :: weight, from, to
    character(len=:), allocatable :: window
    integer           :: c

    view = expression_view(f % component(1), unknowns, designs)
    do c = 2, size(f % component)
       view = expression_view(',', view, expression_view(f % component(c), unknowns, designs))
    end do
    if (allocated(f % integrand)) then
       view = view + expression_view('integral over the ' // part_name(SPACE_FACTOR) // ' of', &
            & expression_view(f % integrand(1), unknowns, designs))
    end if
    if (.not. f % is_integral()) return
    ! over a window of time, its ends
    window = ''
    if (f % windowed) then
       write(from, '(g0.6)') f % window_from
       write(to, '(g0.6)') f % window_to
       window = ' from t = ' // trim(adjustl(from)) // ' to ' // trim(adjustl(to))
    end if
    if (f % weight > 0.0_dp) then
       write(weight, '(g0.6)') f % weight
       view = expression_view('smooth maximum of weight ' // trim(adjustl(weight)) // ' over the ' // &
            & part_name(f % integrated_part) // window // ' of', view)
    else
       view = expression_view('integral over the ' // part_name(f % integrated_part) // window // ' of', view)
    end if
    ! a functional's constant term, after its integral
    if (f % constant_term /= 0.0_dp) then
       write(weight, '(g0.6)') f % constant_term
       view = view + expression_view(trim(adjustl(weight)))
    end if

  end function field_view

  !===================================================================!
  ! Returns the name of the part of a manifold a field is integrated
  ! over
  !===================================================================!

  function part_name(part) result(name)

    integer         , intent(in)  :: part
    character(len=:), allocatable :: name

    select case (part)
    case (WHOLE);         name = 'manifold'
    case (TIME_FACE);     name = 'face of time'
    case (TIME_FACTOR);   name = 'time factor'
    case (SPACE_FACTOR);  name = 'space factor'
    case (DESIGN_FACTOR); name = 'design factor'
    case default;         name = 'face of space'
    end select

  end function part_name

  !===================================================================!
  ! Returns the condition on the manifold a field is on that declares
  ! the most unknowns, since a condition formed before a later
  ! declaration does not name the later unknowns: its index among the
  ! conditions, or zero where no condition is on that manifold.
  !===================================================================!

  pure integer function most_unknowns(term, on) result(most)

    type(residual_term), intent(in) :: term(:)
    type(token)        , intent(in) :: on

    integer :: k

    most = 0
    do k = 1, size(term)
       if (.not. term(k) % manifold % same_support(on)) cycle
       if (most > 0) then
          if (size(term(k) % manifold % unknown_name) <= size(term(most) % manifold % unknown_name)) cycle
       end if
       most = k
    end do

  end function most_unknowns

  !===================================================================!
  ! Returns the names of the unknowns and of the design coordinates of
  ! the manifold of a condition, given by its index among the
  ! conditions. For the index zero no names are returned, and the
  ! leaves are written q<f> and nu.
  !===================================================================!

  subroutine names_of(term, most, unknowns, designs)

    type(residual_term)                  , intent(in)  :: term(:)
    integer                              , intent(in)  :: most
    character(len=MAX_LABEL), allocatable, intent(out) :: unknowns(:), designs(:)

    integer :: f

    allocate(unknowns(0), designs(0))
    if (most == 0) return
    associate (m => term(most) % manifold)
      deallocate(unknowns)
      allocate(unknowns(size(m % unknown_name)))
      do f = 1, size(unknowns)
         unknowns(f) = component_name(m % unknown_name(f), f - findloc(m % unknown_name, m % unknown_name(f), 1) &
              & + 1, count(m % unknown_name == m % unknown_name(f)))
      end do
      if (allocated(m % design_parameter)) designs = [character(len=MAX_LABEL) :: m % design_parameter % name]
    end associate

  end subroutine names_of

  !===================================================================!
  ! Returns the name of component k of a field of n components: the
  ! name alone for one component, name(k) for several
  !===================================================================!

  function component_name(name, k, n) result(text)

    character(len=*), intent(in)  :: name
    integer         , intent(in)  :: k, n
    character(len=:), allocatable :: text

    character(len=12) :: buffer

    text = trim(name)
    if (n == 1) return
    write(buffer, '(i0)') k
    text = text // '(' // trim(buffer) // ')'

  end function component_name

end module view_residual
