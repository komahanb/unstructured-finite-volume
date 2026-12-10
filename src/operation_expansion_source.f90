!=====================================================================!
! Module that states the sources of the expansion along the design:
! what the derivatives of a block's laws along a direction of the
! design contribute where the derivative of the unknown of the same
! order is left out.
!
! Source. The m-th derivative of the law r(q, s) = 0 along a
! direction of the design s is linear in the m-th derivative of the
! state, and what remains is the source of that order,
!
!      (dr/dq) q^(m) = - [ d^m r / ds^m ] with q^(m) left out,
!
! formed by one evaluation of every rule on the jets of the lower
! orders (design_source). The instants, where they are functions of
! the design, add the derivatives of the weights of the rows along
! time (time_source) and move the time of every point (moving_time,
! point_time_rates).
!
! Adjoint source. The o-th derivative of the stationarity in the
! state, (dr/dq)^T mu + dJ/dq = 0, is linear in the o-th derivative of
! the multiplier, and what remains is the source of that order
! (adjoint_source).
!
! Products. The o-th derivative of the multiplier's work on the law's
! partial in each design coordinate, and in each instant, is the
! derivative of the objective of that order (design_products,
! time_products).
!
!        design_source           the source of the state     (dr/dq)
!        adjoint_source          the source of the multiplier (dr/dq)^T
!        design_products         mu . dr/ds
!        time_products           mu . dr/dt
!
! Each reads the rows of a block (residual_operator) or the block
! itself (chain_block), and a stated condition on the design factor
! by its equation (design_condition, stated_derivative,
! stated_partial_jet). The rows projected on a basis have their own
! (projected_design_source, projected_adjoint_source,
! projected_design_products).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_expansion_source

  use util_precision                    , only : dp
  use util_derivative_terms             , only : derivative_terms, mixed_partial, coefficient, symmetric_terms
  use util_derivative_terms             , only : product_derivative
  use util_derivative_terms             , only : operator(*)
  use operation_expression              , only : expression
  use operation_field                   , only : continuous_field
  use operation_derivative_approximation, only : tested_at
  use operation_manifold                , only : discrete_manifold
  use operation_residual_operator       , only : residual_operator, chain_block

  implicit none

  private

  public :: time_source, point_time_rates, time_products
  public :: design_source, adjoint_source, design_products
  public :: stated_derivative, stated_partial_jet, design_condition

contains

  !===================================================================!
  ! Adds the source of the rows along time where the instants move:
  ! each row q(row) - w q(column) of a block's family, its weight w a
  ! function of the steps. Its m-th derivative along the expansion d
  ! with the m-th derivative of the state left out is minus the sum
  ! over j = 1..m of binomial(m, j) times the j-th derivative of w
  ! times the (m - j)-th of q(column); negated, it is added to the
  ! forward source at the row.
  !
  !      C(m, 1) w' q^(m-1) + C(m, 2) w'' q^(m-2) + ...
  !        + C(m, m) w^(m) q
  !
  ! Transposed, the same sum of the multiplier at the row is added to
  ! the adjoint source at the column. The product rule on symmetric
  ! subsets forms the sum, the weight's value standing at zero, since
  ! it multiplies the derivative left out.
  !===================================================================!

  subroutine time_source(blk, d, m, jets, b, transposed)

    type(chain_block), intent(in)    :: blk
    integer          , intent(in)    :: d, m
    real(dp)         , intent(in)    :: jets(:,0:)
    real(dp)         , intent(inout) :: b(:)
    logical          , intent(in)    :: transposed

    integer :: e, read_at, row

    if (.not. allocated(blk % weight_derivative)) return
    do e = 1, size(blk % time_row)
       read_at = blk % time_column(e)
       row     = blk % time_row(e)
       if (transposed) then
          read_at = blk % time_row(e)
          row     = blk % time_column(e)
       end if
       b(row) = b(row) + product_derivative([0.0_dp, blk % weight_derivative(e, 1:m, d)], [jets(read_at, 0:m - 1), 0.0_dp])
    end do

  end subroutine time_source

  !===================================================================!
  ! Returns the derivative along the expansion d of the time of every
  ! point of a block, where its laws read the time: the sum of the
  ! derivatives of the point's instants weighed by their shares. The
  ! time of a point is affine in its instants, and so its derivatives
  ! of the second order and above are zero. Empty where the block's
  ! points keep their times, or along no expansion.
  !
  !      t_p' = (1 - c_i) t_(k-1)' + c_i t_k'
  !===================================================================!

  pure function point_time_rates(blk, points, d) result(rates)

    type(chain_block)      , intent(in) :: blk
    type(discrete_manifold), intent(in) :: points
    integer                , intent(in) :: d
    real(dp), allocatable               :: rates(:)

    real(dp), allocatable :: v(:)
    integer               :: p, l

    if (.not. allocated(blk % point_time_instant)) then
       allocate(rates(0))
       return
    end if
    allocate(rates(size(blk % point_time_instant, 2)), source=0.0_dp)
    if (d < 1 .or. .not. allocated(points % expansion % instants)) return
    v = points % expansion % instant_seed(d, points % num_instants())
    do p = 1, size(rates)
       do l = 1, 2
          if (blk % point_time_instant(l, p) < 1) cycle
          rates(p) = rates(p) + blk % point_time_share(l, p) * v(blk % point_time_instant(l, p))
       end do
    end do

  end function point_time_rates

  !===================================================================!
  ! Returns the time of a point as a quantity over width directions
  ! whose first derivative on each of the first order is its rate and
  ! whose higher derivatives are zero, the time affine in the instants
  !===================================================================!

  pure function moving_time(time, rate, order, width) result(jet)

    real(dp), intent(in)   :: time, rate
    integer , intent(in)   :: order, width
    type(derivative_terms) :: jet

    real(dp) :: unit(order)

    unit = 0.0_dp
    if (order > 0) unit(1) = rate
    jet = symmetric_terms(time, unit, width)

  end function moving_time

  !===================================================================!
  ! Returns the o-th derivative along the expansion d of the sum over
  ! the equation rows not fixed of the multiplier times the rule's
  ! partial in the time, each into the instants the point's time is
  ! a share of: at order zero by the reverse pass of every rule; above,
  ! from one evaluation on the jets over o + 1 directions, the last
  ! seeded on the time, the time itself moving with the instants along
  ! the first o (rates).
  !
  !      total(a) = d^o sum_p ( mu_p dR_p/dt ) dt_p/dt_a,
  !      dt_p/dt_(k-1) = 1 - c_i,  dt_p/dt_k = c_i
  !===================================================================!

  function time_products(blk, jets, mu, o, values, seed, rates, num_instants, divided) result(total)

    type(chain_block)      , intent(in) :: blk
    real(dp)               , intent(in) :: jets(:,0:), mu(:,0:)
    integer                , intent(in) :: o
    real(dp)               , intent(in) :: values(:), seed(:)
    real(dp)               , intent(in) :: rates(:)
    integer                , intent(in) :: num_instants
    logical                , intent(in) :: divided
    real(dp), allocatable               :: total(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r, time
    real(dp), allocatable               :: partial(:), g(:), gd(:), gx(:), x(:)
    logical , allocatable               :: is_fixed(:)
    real(dp)                            :: value, product
    integer                             :: deg, npts, j, p, l, row

    allocate(total(num_instants), source=0.0_dp)
    associate (rows => blk % rows)
      is_fixed = rows % fixed_indicator()
      deg      = rows % stride()
      npts     = size(rows % at)
      allocate(partial(0:o), q(0:deg - 1), g(0:deg - 1), gd(size(values)), x(0:deg - 1), &
           & gx(size(rows % point_positions, 1)))
      design = design_terms(values, seed, o, o + 1)
      do j = 1, rows % laws
         do p = 1, npts
            if (blk % owner(p) /= this_image()) cycle
            row = rows % at(p) + rows % primary(j) + 1
            if (is_fixed(row)) cycle
            if (o == 0) then
               x = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
               call rows % rules(j) % gradient_at(x, values, value, g, rows % point_positions(:, p), g_design=gd, &
                    & g_position=gx)
               product = mu(row, 0) * gx(1)
            else
               call tuple_jets(jets(rows % at(p) + 1:rows % at(p) + deg, 0:o), o, q)
               time = moving_time(rows % point_positions(1, p), rates(p), o, o + 1)
               call time % set_coefficient(2**o, 1.0_dp)
               r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), time_jet=time)
               call partial_jet(r, o, partial)
               product = product_derivative(mu(row, 0:o), partial)
            end if
            do l = 1, 2
               if (blk % point_time_instant(l, p) < 1) cycle
               total(blk % point_time_instant(l, p)) = total(blk % point_time_instant(l, p)) &
                    & + blk % point_time_share(l, p) * product
            end do
         end do
      end do
      call summed_over_images(rows, divided, total)
    end associate

  end function time_products

  !===================================================================!
  ! Adds the m-th derivative along the design coordinate d of every
  ! equation row at the points not fixed, with the m-th derivative of
  ! the state left out, negated: each component of a point's tuple
  ! enters as the quantity whose k-th derivative is the k-th jet
  ! coefficient for k below m and zero at m, the coordinate d as the
  ! quantity with derivative one; the coefficient of the full subset of
  ! m directions is the m-th derivative by the product rule on subsets.
  ! Each image forms the rows of the points it owns, summed over the
  ! images where the points are divided among them (divided).
  !
  !      q(c) = [ q_c, q_c', ..., q_c^(m-1), 0 ]  along d
  !===================================================================!

  subroutine design_source(rows, jets, m, values, seed, owner, divided, b, rates)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:)
    integer                , intent(in)    :: m
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: b(:)
    ! the derivative of each point's time along the expansion, where
    ! the laws read the time and the instants move; empty, none moves
    real(dp)               , intent(in)    :: rates(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: source(:)
    integer                             :: deg, npts, j, p, c, k, row

    if (allocated(rows % projected)) then
       call projected_design_source(rows, jets, m, values, seed, owner, divided, b)
       return
    end if
    is_fixed = rows % fixed_indicator()
    deg      = rows % stride()
    npts     = size(rows % at)
    design   = design_terms(values, seed, m, m)
    allocate(q(0:deg - 1))
    allocate(source(size(b)), source=0.0_dp)
    do j = 1, rows % laws
       do p = 1, npts
          if (owner(p) /= this_image()) cycle
          row = rows % at(p) + rows % primary(j) + 1
          if (is_fixed(row)) cycle
          do c = 0, deg - 1
             q(c) = derivative_terms(jets(rows % at(p) + c + 1, 0), m)
             do k = 1, m - 1
                call q(c) % set_symmetric(k, jets(rows % at(p) + c + 1, k))
             end do
          end do
          if (size(rates) > 0) then
             r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), &
                  & time_jet=moving_time(rows % point_positions(1, p), rates(p), m, m))
          else
             r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p))
          end if
          source(row) = -mixed_partial(r)
       end do
    end do
    call summed_over_images(rows, divided, source)
    b = b + source

  end subroutine design_source

  !===================================================================!
  ! Returns the m-th derivative along the design coordinate d of the
  ! value a face condition states: the condition g(u) = u - h(x, nu)
  ! evaluated on a state without derivatives, so that the m-th
  ! coefficient is -h^(m), negated
  !===================================================================!

  real(dp) function stated_derivative(equation, m, values, seed, position)

    type(continuous_field), intent(in) :: equation
    integer               , intent(in) :: m
    real(dp)              , intent(in) :: values(:), seed(:)
    real(dp)              , intent(in) :: position(:)

    type(expression)                    :: g
    type(derivative_terms), allocatable :: q(:)

    g = equation % graph(1)
    allocate(q(0:g % num_components() - 1), source=derivative_terms(0.0_dp, m))
    stated_derivative = -mixed_partial(g % at_instant(q, design_terms(values, seed, m, m), position))

  end function stated_derivative

  !===================================================================!
  ! Returns the derivatives along the design coordinate d, to order o,
  ! of the partial derivative in the coordinate i of the value a face
  ! condition states: slope(k) = d^k/dnu_d^k (dh/dnu_i), from one
  ! evaluation over o + 1 directions, the last seeded on i
  !===================================================================!

  function stated_partial_jet(equation, i, seed, o, values, position) result(slope)

    type(continuous_field), intent(in) :: equation
    integer               , intent(in) :: i, o
    real(dp)              , intent(in) :: seed(:), values(:)
    real(dp)              , intent(in) :: position(:)
    real(dp), allocatable              :: slope(:)

    type(expression)                    :: g
    type(derivative_terms), allocatable :: q(:), nu(:)
    type(derivative_terms)              :: r

    g  = equation % graph(1)
    nu = design_terms(values, seed, o, o + 1)
    call nu(i) % set_coefficient(2**o, 1.0_dp)
    allocate(q(0:g % num_components() - 1), source=derivative_terms(0.0_dp, o + 1))
    r = g % at_instant(q, nu, position)
    allocate(slope(0:o))
    call partial_jet(r, o, slope)
    slope = -slope

  end function stated_partial_jet

  !===================================================================!
  ! Adds the source of the adjoint expansion at order o along the
  ! design coordinate d: for every equation row not fixed and every
  ! component of its point, the o-th derivative along d of the
  ! multiplier times the partial of the equation in the component, the
  ! multiplier's o-th derivative left out, subtracted from rhs at the
  ! component. The partial's derivatives along d come from one
  ! evaluation of the equation on the jets over o + 1 directions, the
  ! last seeded on the component: its coefficients on the first k
  ! directions with the last are the k-th derivatives of the partial.
  !
  !      rhs(comp) -= d^o ( mu(row) dR_row/dq_comp ),
  !                   the o-th derivative of mu left out
  !===================================================================!

  subroutine adjoint_source(rows, jets, mu, o, values, seed, owner, divided, rhs, rates)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:), mu(:,0:)
    integer                , intent(in)    :: o
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: rhs(:)
    ! the derivative of each point's time along the expansion, as in
    ! design_source; empty, none moves
    real(dp)               , intent(in)    :: rates(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r, time
    real(dp), allocatable               :: partial(:), source(:), x(:), dx(:), g(:), gt(:), gd(:), gdt(:)
    logical, allocatable                :: is_fixed(:)
    integer, allocatable                :: reads(:)
    logical                             :: admitted
    integer                             :: deg, npts, j, p, c, row, m

    if (allocated(rows % projected)) then
       call projected_adjoint_source(rows, jets, mu, o, values, seed, owner, divided, rhs)
       return
    end if
    is_fixed = rows % fixed_indicator()
    deg      = rows % stride()
    npts     = size(rows % at)
    allocate(partial(0:o), source=0.0_dp)
    allocate(source(size(rhs)), source=0.0_dp)
    ! at order one, the derivative along d of the partial in every
    ! component from one pass at each row (tangent_gradient_at), no
    ! point moving along the expansion, where
    ! every rule admits it:
    !
    !      source(comp) -= mu(row) (dR_row/dq_comp)'
    if (o == 1 .and. size(rates) == 0) then
       allocate(x(0:deg - 1), dx(0:deg - 1), g(0:deg - 1), gt(0:deg - 1), gd(size(values)), gdt(size(values)))
       admitted = .true.
       laws: do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             x  = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
             dx = jets(rows % at(p) + 1:rows % at(p) + deg, 1)
             call rows % rules(j) % tangent_gradient_at(x, dx, values, seed, g, gd, gt, gdt, &
                  & rows % point_positions(:, p), admitted)
             if (.not. admitted) exit laws
             source(rows % at(p) + 1:rows % at(p) + deg) = source(rows % at(p) + 1:rows % at(p) + deg) &
                  & - mu(row, 0) * gt
          end do
       end do laws
       if (admitted) then
          call summed_over_images(rows, divided, source)
          rhs = rhs + source
          return
       end if
       source = 0.0_dp
    end if
    design = design_terms(values, seed, o, o + 1)
    allocate(q(0:deg - 1))
    do j = 1, rows % laws
       ! the components the rule reads: its partial in any other is
       ! zero
       call rows % rules(j) % read_components(reads)
       do p = 1, npts
          if (owner(p) /= this_image()) cycle
          row = rows % at(p) + rows % primary(j) + 1
          if (is_fixed(row)) cycle
          call tuple_jets(jets(rows % at(p) + 1:rows % at(p) + deg, 0:o), o, q)
          do m = 1, size(reads)
             c = reads(m)
             call q(c) % set_coefficient(2**o, 1.0_dp)
             if (size(rates) > 0) then
                time = moving_time(rows % point_positions(1, p), rates(p), o, o + 1)
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), time_jet=time)
             else
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p))
             end if
             call q(c) % set_coefficient(2**o, 0.0_dp)
             call partial_jet(r, o, partial)
             source(rows % at(p) + c + 1) = source(rows % at(p) + c + 1) &
                  & - product_derivative([mu(row, 0:o - 1), 0.0_dp], partial)
          end do
       end do
    end do
    call summed_over_images(rows, divided, source)
    rhs = rhs + source

  end subroutine adjoint_source

  !===================================================================!
  ! Returns the o-th derivative along the design coordinate d of the
  ! sum over the equation rows not fixed of the multiplier times the
  ! partial of the equation in the design coordinate i, every jet
  ! complete to order o: at order zero by the reverse pass of every
  ! rule, all coordinates at once; above, the partial's derivatives
  ! from one evaluation on the jets over o + 1 directions, the last
  ! seeded on the coordinate i.
  !
  !      total(i) = d^o ( mu_1 dR_1/dnu_i + mu_2 dR_2/dnu_i + ... )
  !===================================================================!

  function design_products(rows, jets, mu, o, values, seed, owner, divided, rates) result(total)

    type(residual_operator), intent(in) :: rows
    real(dp)               , intent(in) :: jets(:,0:), mu(:,0:)
    integer                , intent(in) :: o
    real(dp)               , intent(in) :: values(:), seed(:)
    integer                , intent(in) :: owner(:)
    logical                , intent(in) :: divided
    ! the derivative of each point's time along the expansion, as in
    ! design_source; empty, none moves
    real(dp)               , intent(in) :: rates(:)
    real(dp), allocatable               :: total(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    real(dp), allocatable               :: partial(:), g(:), gd(:), x(:), dx(:), gt(:), gdt(:)
    logical, allocatable                :: is_fixed(:)
    real(dp)                            :: value
    logical                             :: admitted
    integer                             :: deg, npts, j, p, i, row

    if (allocated(rows % projected)) then
       total = projected_design_products(rows, jets, mu, o, values, seed, owner, divided)
       return
    end if
    is_fixed = rows % fixed_indicator()
    deg      = rows % stride()
    npts     = size(rows % at)
    allocate(total(size(values)), source=0.0_dp)
    if (o == 0) then
       allocate(g(0:deg - 1), gd(size(values)), x(0:deg - 1))
       do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             x = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
             call rows % rules(j) % gradient_at(x, values, value, g, rows % point_positions(:, p), g_design=gd)
             total = total + mu(row, 0) * gd
          end do
       end do
       call summed_over_images(rows, divided, total)
       return
    end if
    ! at order one, the partial in every coordinate and its derivative
    ! along d from one pass at each row (tangent_gradient_at), no point
    ! moving along the expansion, where
    ! every rule admits it:
    !
    !      total(i) = mu'(row) dR/dnu_i + mu(row) (dR/dnu_i)'
    if (o == 1 .and. size(rates) == 0) then
       allocate(g(0:deg - 1), gd(size(values)), x(0:deg - 1), dx(0:deg - 1), gt(0:deg - 1), gdt(size(values)))
       admitted = .true.
       laws: do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             x  = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
             dx = jets(rows % at(p) + 1:rows % at(p) + deg, 1)
             call rows % rules(j) % tangent_gradient_at(x, dx, values, seed, g, gd, gt, gdt, &
                  & rows % point_positions(:, p), admitted)
             if (.not. admitted) exit laws
             total = total + mu(row, 1) * gd + mu(row, 0) * gdt
          end do
       end do laws
       if (admitted) then
          call summed_over_images(rows, divided, total)
          return
       end if
       total = 0.0_dp
    end if
    allocate(partial(0:o), q(0:deg - 1))
    do i = 1, size(values)
       design = design_terms(values, seed, o, o + 1)
       call design(i) % set_coefficient(2**o, 1.0_dp)
       do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             call tuple_jets(jets(rows % at(p) + 1:rows % at(p) + deg, 0:o), o, q)
             if (size(rates) > 0) then
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), &
                     & time_jet=moving_time(rows % point_positions(1, p), rates(p), o, o + 1))
             else
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p))
             end if
             call partial_jet(r, o, partial)
             total(i) = total(i) + product_derivative(mu(row, 0:o), partial)
          end do
       end do
    end do
    call summed_over_images(rows, divided, total)

  end function design_products

  !===================================================================!
  ! Adds the source of the expansion projected on the cells: as
  ! design_source, with the point replaced by the site. This and the
  ! two after it are the projected sources and products: the tuple's
  ! jets along the design at a site formed by the basis from the nodes'
  ! columns; the m-th derivative of the rule's value tested into the
  ! rows of the instance's nodes; the multiplier at a site, of the
  ! rule's equation, the sum of the rows' multipliers times the weight
  ! and the test function; and the partial in a component of the site's
  ! tuple returned to the nodes' components by the basis that formed
  ! it. An instance belongs to the image of its first node, and where
  ! the points are divided among the images (divided) the sums are
  ! taken over them once.
  !
  !      nodes' columns --basis--> jets at a site --rule--> tested into
  !                                                         the rows
  !===================================================================!

  subroutine projected_design_source(rows, jets, m, values, seed, owner, divided, b)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:)
    integer                , intent(in)    :: m
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: b(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: source(:), formed(:,:)
    integer                             :: width, nq, j, f, d, n, e, qp, s, c, k, i, p, row, o
    real(dp)                            :: value

    is_fixed = rows % fixed_indicator()
    width    = size(rows % projected % formed, 2)
    design   = design_terms(values, seed, m, m)
    allocate(q(0:width - 1))
    allocate(source(size(b)), source=0.0_dp)
    allocate(formed(width * rows % sites % num_vertices(), 0:m - 1))
    do o = 0, m - 1
       formed(:, o) = rows % formed_at_sites(jets(:, o))
    end do
    associate (pr => rows % projected, el => rows % projected % elements)
      nq = el % num_quadrature_points()
      do j = 1, rows % laws
         f = pr % tested(1, j)
         d = pr % tested(2, j)
         do n = 1, size(pr % element_cell)
            if (owner(abs(pr % element_point(1, n))) /= this_image()) cycle
            e = pr % element_cell(n)
            do qp = 1, nq
               s = rows % sites % vertex_of(n, qp)
               if (.not. tested_at(el, d, qp, e)) cycle
               do c = 0, width - 1
                  q(c) = derivative_terms(formed((s - 1) * width + c + 1, 0), m)
                  do k = 1, m - 1
                     call q(c) % set_symmetric(k, formed((s - 1) * width + c + 1, k))
                  end do
               end do
               r     = rows % rules(j) % at_instant(q, design, rows % site_positions(:, s))
               value = -mixed_partial(r)
               do i = 1, size(pr % element_point, 1)
                  p = pr % element_point(i, n)
                  if (p < 1) cycle
                  do k = 0, el % num_coefficients() - 1
                     row = rows % at(p) + pr % coefficient_row(k, f) + 1
                     if (is_fixed(row)) cycle
                     source(row) = source(row) + value * el % test(d, k, i, qp, e)
                  end do
               end do
            end do
         end do
      end do
      ! the natural loads along the design's direction: their rate at
      ! the first order, none above where the data are affine in it
      if (allocated(pr % load_rate)) then
         if (m > 1 .and. .not. pr % load_affine .and. any(pr % load_rate /= 0.0_dp)) then
            error stop 'operation_expansion_source: the design rate of a natural condition''s data not affine in the &
                 &design is stated to first order, as a fixed value''s'
         end if
         if (m == 1) then
            do n = 1, size(pr % load_point)
               p = pr % load_point(n)
               if (p < 1) cycle
               if (owner(p) /= this_image()) cycle
               row = rows % at(p) + pr % load_row(n) + 1
               if (is_fixed(row)) cycle
               source(row) = source(row) - dot_product(pr % load_rate(:, n), seed)
            end do
         end if
      end if
    end associate
    call summed_over_images(rows, divided, source)
    b = b + source

  end subroutine projected_design_source

  !===================================================================!
  ! Adds the source of the adjoint expansion projected on the cells: as
  ! adjoint_source, with the point replaced by the site, the multiplier
  ! at a site the sum of the rows' multipliers times the weight and the
  ! test function, and the partial returned to the nodes' components by
  ! the basis
  !===================================================================!

  subroutine projected_adjoint_source(rows, jets, mu, o, values, seed, owner, divided, rhs)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:), mu(:,0:)
    integer                , intent(in)    :: o
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: rhs(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: source(:), formed(:,:), lambda(:), partial(:)
    integer , allocatable               :: reads(:)
    integer                             :: width, nq, j, f, d, n, e, qp, s, c, k, i, p, row, i2, p2, k2, offset, dd, m
    real(dp)                            :: value, tau

    is_fixed = rows % fixed_indicator()
    width    = size(rows % projected % formed, 2)
    design   = design_terms(values, seed, o, o + 1)
    allocate(q(0:width - 1), lambda(0:o - 1), partial(0:o))
    allocate(source(size(rhs)), source=0.0_dp)
    allocate(formed(width * rows % sites % num_vertices(), 0:o))
    do k = 0, o
       formed(:, k) = rows % formed_at_sites(jets(:, k))
    end do
    associate (pr => rows % projected, el => rows % projected % elements)
      nq = el % num_quadrature_points()
      do j = 1, rows % laws
         f = pr % tested(1, j)
         d = pr % tested(2, j)
         ! the components the rule reads: its partial in any other is
         ! zero
         call rows % rules(j) % read_components(reads)
         do n = 1, size(pr % element_cell)
            if (owner(abs(pr % element_point(1, n))) /= this_image()) cycle
            e = pr % element_cell(n)
            do qp = 1, nq
               s = rows % sites % vertex_of(n, qp)
               if (.not. tested_at(el, d, qp, e)) cycle
               ! the multiplier of the rule at the site, to the order
               ! below o, the o-th left out
               lambda = 0.0_dp
               do i = 1, size(pr % element_point, 1)
                  p = pr % element_point(i, n)
                  if (p < 1) cycle
                  do k = 0, el % num_coefficients() - 1
                     row = rows % at(p) + pr % coefficient_row(k, f) + 1
                     if (is_fixed(row)) cycle
                     tau    = el % test(d, k, i, qp, e)
                     lambda = lambda + tau * mu(row, 0:o - 1)
                  end do
               end do
               call tuple_jets(formed((s - 1) * width + 1:s * width, 0:o), o, q)
               do m = 1, size(reads)
                  c = reads(m)
                  call q(c) % set_coefficient(2**o, 1.0_dp)
                  r = rows % rules(j) % at_instant(q, design, rows % site_positions(:, s))
                  call q(c) % set_coefficient(2**o, 0.0_dp)
                  call partial_jet(r, o, partial)
                  value = -product_derivative([lambda, 0.0_dp], partial)
                  dd = pr % formed(0, c + 1)
                  do i2 = 1, size(pr % element_point, 1)
                     p2 = abs(pr % element_point(i2, n))
                     do k2 = 0, el % num_coefficients() - 1
                        offset = pr % formed(k2 + 1, c + 1)
                        if (offset < 0) cycle
                        source(rows % at(p2) + offset + 1) = source(rows % at(p2) + offset + 1) &
                             & + el % basis(dd, k2, i2, qp, e) * value
                     end do
                  end do
               end do
            end do
         end do
      end do
    end associate
    call summed_over_images(rows, divided, source)
    rhs = rhs + source

  end subroutine projected_adjoint_source

  !===================================================================!
  ! Returns the design products projected on the cells: as
  ! design_products, with the point replaced by the site. Where the
  ! points of the elements move with the design, at order zero, the
  ! rate of each tested rule in the design coordinate l adds the rate
  ! of the test functions, the rate of the tuple the basis forms, and
  ! the rule's partial in the position times the motion v of the site:
  !
  !      dR/ds_l = sum of dtau/ds_l r + tau (g . dq/ds_l + dr/dx . v_l)
  !===================================================================!

  function projected_design_products(rows, jets, mu, o, values, seed, owner, divided) result(total)

    type(residual_operator), intent(in) :: rows
    real(dp)               , intent(in) :: jets(:,0:), mu(:,0:)
    integer                , intent(in) :: o
    real(dp)               , intent(in) :: values(:), seed(:)
    integer                , intent(in) :: owner(:)
    logical                , intent(in) :: divided
    real(dp), allocatable               :: total(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: formed(:,:), lambda(:), partial(:), g(:), gd(:), gx(:), formed_rate(:,:)
    real(dp), allocatable               :: lambda_rate(:)
    integer                             :: width, nq, j, f, d, n, e, qp, s, k, i, p, row, l, first, along
    real(dp)                            :: value, tau
    logical                             :: moving

    is_fixed = rows % fixed_indicator()
    width    = size(rows % projected % formed, 2)
    allocate(total(size(values)), source=0.0_dp)
    allocate(q(0:width - 1), lambda(0:o), partial(0:o), g(0:width - 1), gd(size(values)))
    allocate(formed(width * rows % sites % num_vertices(), 0:o))
    do k = 0, o
       formed(:, k) = rows % formed_at_sites(jets(:, k))
    end do
    ! the tuples' rates in each design coordinate, where the points move
    moving = rows % projected % elements % moves() .and. o == 0
    if (moving) then
       allocate(formed_rate(width * rows % sites % num_vertices(), size(values)))
       do l = 1, size(values)
          formed_rate(:, l) = rows % formed_at_sites(jets(:, 0), along=l)
       end do
       allocate(gx(size(rows % site_positions, 1)), lambda_rate(size(values)))
       first = size(rows % site_positions, 1) - rows % projected % elements % dimension + 1
    end if
    associate (pr => rows % projected, el => rows % projected % elements)
      nq = el % num_quadrature_points()
      do l = 1, merge(1, size(values), o == 0)
         if (o > 0) then
            design = design_terms(values, seed, o, o + 1)
            call design(l) % set_coefficient(2**o, 1.0_dp)
         end if
         do j = 1, rows % laws
            f = pr % tested(1, j)
            d = pr % tested(2, j)
            do n = 1, size(pr % element_cell)
               if (owner(abs(pr % element_point(1, n))) /= this_image()) cycle
               e = pr % element_cell(n)
               do qp = 1, nq
                  s = rows % sites % vertex_of(n, qp)
                  if (.not. tested_at(el, d, qp, e)) cycle
                  lambda = 0.0_dp
                  do i = 1, size(pr % element_point, 1)
                     p = pr % element_point(i, n)
                     if (p < 1) cycle
                     do k = 0, el % num_coefficients() - 1
                        row = rows % at(p) + pr % coefficient_row(k, f) + 1
                        if (is_fixed(row)) cycle
                        tau    = el % test(d, k, i, qp, e)
                        lambda = lambda + tau * mu(row, 0:o)
                     end do
                  end do
                  if (moving) then
                     call rows % rules(j) % gradient_at(formed((s - 1) * width + 1:s * width, 0), &
                          & values, value, g, rows % site_positions(:, s), g_design=gd, g_position=gx)
                     total = total + lambda(0) * gd
                     ! the rate of the multiplier at the site, by the rates
                     ! of the test functions
                     lambda_rate = 0.0_dp
                     do i = 1, size(pr % element_point, 1)
                        p = pr % element_point(i, n)
                        if (p < 1) cycle
                        do k = 0, el % num_coefficients() - 1
                           row = rows % at(p) + pr % coefficient_row(k, f) + 1
                           if (is_fixed(row)) cycle
                           do along = 1, size(values)
                              lambda_rate(along) = lambda_rate(along) + el % test_rate(d, k, i, qp, e, along) * mu(row, 0)
                           end do
                        end do
                     end do
                     do along = 1, size(values)
                        total(along) = total(along) + lambda_rate(along) * value + lambda(0) &
                             & * (dot_product(g, formed_rate((s - 1) * width + 1:s * width, along)) &
                             &    + dot_product(gx(first:), el % position_rate(:, qp, e, along)))
                     end do
                     cycle
                  end if
                  if (o == 0) then
                     call rows % rules(j) % gradient_at(formed((s - 1) * width + 1:s * width, 0), &
                          & values, value, g, rows % site_positions(:, s), g_design=gd)
                     total = total + lambda(0) * gd
                     cycle
                  end if
                  call tuple_jets(formed((s - 1) * width + 1:s * width, 0:o), o, q)
                  r = rows % rules(j) % at_instant(q, design, rows % site_positions(:, s))
                  call partial_jet(r, o, partial)
                  total(l) = total(l) + product_derivative(lambda, partial)
               end do
            end do
         end do
      end do
      ! the natural loads, of the design rates of their data: affine in
      ! the design, a load's rate is the same along it at every order
      if (allocated(pr % load_rate)) then
         if (o > 0 .and. .not. pr % load_affine .and. any(pr % load_rate /= 0.0_dp)) then
            error stop 'operation_expansion_source: the design rate of a natural condition''s data not affine in the &
                 &design is stated to first order, as a fixed value''s'
         end if
         do n = 1, size(pr % load_point)
            p = pr % load_point(n)
            if (p < 1) cycle
            if (owner(p) /= this_image()) cycle
            row = rows % at(p) + pr % load_row(n) + 1
            if (is_fixed(row)) cycle
            if (o == 0) then
               total = total + mu(row, 0) * pr % load_rate(:, n)
            else
               do l = 1, size(values)
                  total(l) = total(l) + product_derivative(mu(row, 0:o), [pr % load_rate(l, n), spread(0.0_dp, 1, o)])
               end do
            end if
         end do
      end if
    end associate
    call summed_over_images(rows, divided, total)

  end function projected_design_products

  !===================================================================!
  ! Returns the condition on the design factor at the design values:
  ! given = -g(nu_0) and slope(i) = dg/dnu_i, so that nu_k - nu_k0 = 0
  ! gives zero and the k-th unit vector. Each slope by a jet of one
  ! direction, seeded on nu_i: a jet of every coordinate's direction
  ! stores the mixed derivatives of every subset of them, 2^48 terms
  ! for the 48 strips of the rotor.
  !===================================================================!

  subroutine design_condition(equation, values, given, slope)

    type(continuous_field), intent(in)  :: equation
    real(dp)              , intent(in)  :: values(:)
    real(dp)              , intent(out) :: given
    real(dp), allocatable , intent(out) :: slope(:)

    type(expression)                    :: g
    type(derivative_terms), allocatable :: q(:), nu(:)
    type(derivative_terms)              :: r
    integer                             :: i, j, nd

    g  = equation % graph(1)
    nd = size(values)
    allocate(nu(nd), slope(nd))
    allocate(q(0:g % num_components() - 1), source=derivative_terms(0.0_dp, 1))
    given = 0.0_dp
    do i = 1, max(nd, 1)
       do j = 1, nd
          nu(j) = derivative_terms(values(j), 1)
       end do
       if (nd > 0) call nu(i) % set_direction(1, 1.0_dp)
       r     = g % at_instant(q, nu)
       given = -coefficient(r, 0)
       if (nd > 0) slope(i) = coefficient(r, 1)
    end do

  end subroutine design_condition

  !===================================================================!
  ! Returns the jets of the design vector over a width of directions:
  ! each coordinate the quantity whose derivative on the first
  ! direction (symmetric over the expansion's) is its entry of the
  ! seed, the seed being the unit vector of a coordinate or a direction
  ! in the design
  !===================================================================!

  function design_terms(values, seed, order, width) result(nu)

    real(dp), intent(in) :: values(:), seed(:)
    integer , intent(in) :: order, width
    type(derivative_terms), allocatable :: nu(:)

    real(dp), allocatable :: unit(:)
    integer               :: i

    if (size(seed) /= size(values)) then
       error stop 'operation_expansion_source: a seed of the expansion has one entry per design coordinate'
    end if
    allocate(unit(order), source=0.0_dp)
    if (order > 0) unit(1) = 1.0_dp
    allocate(nu(size(values)))
    do i = 1, size(values)
       nu(i) = symmetric_terms(values(i), seed(i) * unit, width)
    end do

  end function design_terms

  !===================================================================!
  ! Returns into q the jets of a point's or a site's tuple, complete to
  ! order o over o + 1 directions: component c the quantity whose k-th
  ! derivative along the first o directions, symmetric over them, is
  ! columns(c, k), the last direction left for a seed.
  !===================================================================!

  pure subroutine tuple_jets(columns, o, q)

    real(dp)              , intent(in)    :: columns(0:,0:)
    integer               , intent(in)    :: o
    type(derivative_terms), intent(inout) :: q(0:)

    integer :: c

    do c = 0, size(columns, 1) - 1
       q(c) = symmetric_terms(columns(c, 0), columns(c, 1:o), o + 1)
    end do

  end subroutine tuple_jets

  !===================================================================!
  ! Returns into partial the derivatives along the expansion, to order
  ! o, of the partial of an evaluation in the quantity seeded on the
  ! last of its o + 1 directions: the k-th is its coefficient on the
  ! first k directions with the last.
  !
  !      partial(k) = coefficient(r, 2^k - 1 + 2^o)
  !===================================================================!

  pure subroutine partial_jet(r, o, partial)

    type(derivative_terms), intent(in)  :: r
    integer               , intent(in)  :: o
    real(dp)              , intent(out) :: partial(0:)

    integer :: k

    do k = 0, o
       partial(k) = coefficient(r, 2**k - 1 + 2**o)
    end do

  end subroutine partial_jet

  !===================================================================!
  ! Sums x over the images where the points of the rows are divided
  ! among them (divided); otherwise each image's x is its own
  !===================================================================!

  subroutine summed_over_images(rows, divided, x)

    type(residual_operator), intent(in)    :: rows
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: x(:)

    if (divided) call rows % over_images % co_sum([x], into=x, proportions=[1.0_dp])

  end subroutine summed_over_images

end module operation_expansion_source
