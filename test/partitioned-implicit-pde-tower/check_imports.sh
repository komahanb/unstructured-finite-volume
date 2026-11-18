#!/bin/bash
# The partitioned PDE tower's import group, keyed PER LEVEL.
#
# Levels are the implementation architecture, so the dependency
# ceiling rises level by level - never group by group. A level source
# may `use` only the framework modules its own rung has been
# granted, and a directory with sources but no allowlist fails
# closed.
#
# common/ is NOT a hole in the stratification. Each shared fixture
# is keyed by FILE and classified by the first level that earns it:
#
#     partitioned_pde_assert            below everything (nothing)
#     chain_carriers_fixture            earned at Level 0
#     chain_relations_fixture           earned at Level 1
#     chain_algebra_fixture             earned at Level 2
#     shifted_laplacian_fixture         earned at Level 6
#     partitioned_shifted_laplacian     earned at Level 8
#
# so Level 5 cannot reach the Level-6 operator, and Level 7 cannot
# reach the Level-8 composite. The per-file keying also proves the
# assert module's freedom from framework imports mechanically
# rather than by comment.
#
# The fixture ladder is the tower's own stratification applied to
# itself. Level 0 declares carriers and may reach ONLY the carrier
# fixture; the relation fixture is one rung above it and is out of
# reach. A Level-0 source that says
#
#     use chain_relations_fixture
#
# is a layering violation and this group must refuse it - which
# --selftest asserts directly on the allowlists, and the tower's
# history once got wrong.
#
# This is deliberately a NON-DERIVATIVE-FAMILY client: the
# derivative and adjoint fixtures, and operation_linearization,
# are forbidden at every level.

here="$(cd "$(dirname "$0")" && pwd)"

intrinsics="iso_fortran_env iso_c_binding ieee_arithmetic ieee_exceptions ieee_features"

allowed_for() {
    case "$1" in
        # ---- shared fixtures, keyed by the level that earns them
        #
        # 2026-08-16: graph_carrier is retired as a domain source, and
        # the one grant it used to carry splits into four. Each source
        # gets ONLY the part it uses, and the four rules are these:
        #
        #   graph_fractal            identity - granted broadly, because
        #                            WHICH set is a question everything
        #                            asks
        #   map_set_representation granted only where a representation
        #                            is CONSTRUCTED
        #   map_set            granted only where one is BOUND or
        #                            QUERIED
        #   map_set_store      granted only where a subobject is
        #                            DECLARED, provenance is ASSERTED,
        #                            or a transport is CALLED
        #
        # The store is the set map with the label map and the
        # inclusion map beside it (1167b53). Declaring a subobject
        # binds extension, label and embedding TOGETHER so no
        # half-described set escapes, and the transports read the
        # embedding through the store, so a caller of a transport
        # must supply the store even where it reads no label.
        common/partitioned_pde_assert.f90) echo "" ;;
        # Constructs the three chain carriers: the only source here
        # that builds a representation.
        common/chain_carriers_fixture.f90) echo "graph_fractal map_set_representation map_set" ;;
        common/chain_relations_fixture.f90) echo "graph_fractal map_set relation_finitary relation_binary" ;;
        common/chain_algebra_fixture.f90) echo "graph_fractal map_set relation_finitary relation_algebra relation_binary" ;;
        # The operation holds an identity and a count. No map.
        common/shifted_laplacian_fixture.f90) echo "graph_fractal operation_action view_directed field_calculus field_stored operation_differential" ;;
        # Copies the state onto each part and assembles the owned
        # values into the whole, both along the part's share of it: the
        # transfers of the template, which read no store, so it
        # constructs no representation and declares no subobject.
        common/partitioned_shifted_laplacian_fixture.f90) echo "graph_fractal operation_action view_directed field_calculus view_directed_stored field_stored transform_partitioner transform_correspondence relation_correspondence map_set shifted_laplacian_fixture" ;;
        common)            echo "__no_allowlist__" ;;

        # ---- L0: sets only. NOTHING relational.
        level-0-carrier)   echo "partitioned_pde_assert chain_carriers_fixture graph_fractal map_set" ;;
        # ---- L1: + the relation nucleus
        level-1-relation)  echo "partitioned_pde_assert chain_carriers_fixture chain_relations_fixture graph_fractal map_set relation_finitary relation_binary" ;;
        # ---- L2: + relation algebra
        level-2-relation-algebra) echo "partitioned_pde_assert chain_carriers_fixture chain_relations_fixture chain_algebra_fixture graph_fractal map_set relation_finitary relation_algebra relation_binary" ;;
        # ---- L3: + the directed graph realization. No partitioner.
        #          A level that REALIZES a stored_graph must describe
        #          that graph's own carriers - they are its declared
        #          domains, distinct from the oracle's - and describing
        #          means constructing a representation. So every level
        #          from here on earns map_set_representation by
        #          building one, not by inheriting a permission.
        level-3-graph)     echo "partitioned_pde_assert chain_carriers_fixture chain_relations_fixture graph_fractal map_set_representation map_set relation_finitary relation_binary view_directed view_directed_stored" ;;
        # ---- L4: + the partitioner. Graph-to-graph only; no field.
        #          Declares the owned, borrowed and overlap subobjects
        #          of a part's carrier - hence the store.
        level-4-graph-calculus) echo "partitioned_pde_assert chain_carriers_fixture chain_relations_fixture chain_algebra_fixture graph_fractal map_set_representation map_set map_set_store view_directed relation_finitary relation_algebra relation_binary view_directed_stored transform_partitioner" ;;
        # ---- L5: + fields and transport. NO differential operator.
        #          The one level that both DECLARES a subset of its
        #          own and ASSERTS where a transported domain came from.
        level-5-field-calculus) echo "partitioned_pde_assert graph_fractal map_set_representation map_set map_set_store view_directed field_calculus view_directed_stored field_stored transform_partitioner transform_correspondence relation_correspondence" ;;
        # ---- L6: + the differential operator and its fixture.
        #          Still no solver. Transport declares subobjects;
        #          the refusal builds a foreign carrier, and is keyed
        #          below.
        level-6-discretization) echo "partitioned_pde_assert shifted_laplacian_fixture graph_fractal map_set_representation map_set map_set_store view_directed field_calculus view_directed_stored field_stored transform_partitioner transform_correspondence relation_correspondence operation_differential" ;;
        level-6-discretization/refusal.f90) echo "partitioned_pde_assert shifted_laplacian_fixture graph_fractal map_set_representation map_set field_calculus view_directed_stored field_stored operation_differential" ;;
        # ---- L7: + minimization. Consumes Level 6, not Level 8.
        level-7-minimization) echo "partitioned_pde_assert shifted_laplacian_fixture graph_fractal map_set_representation map_set view_directed field_calculus view_directed_stored field_stored operation_gmres" ;;
        # ---- L8: + the partitioned constitution, which consumes L6.
        #          It asks its domains WHICH and nothing else, so it is
        #          granted identity alone - no map of any kind.
        level-8-constitution) echo "partitioned_pde_assert shifted_laplacian_fixture partitioned_shifted_laplacian_fixture graph_fractal view_directed field_calculus view_directed_stored field_stored operation_gmres" ;;
        # ---- L9: the statement, consuming Level 8 and the solver.
        level-9-statement) echo "partitioned_pde_assert shifted_laplacian_fixture partitioned_shifted_laplacian_fixture graph_fractal map_set_representation map_set view_directed field_calculus view_directed_stored field_stored operation_gmres" ;;

        *)                 echo "__no_allowlist__" ;;
    esac
}

# The per-file key wins; the level's is the fallback. A source whose
# level has no allowlist either fails closed.
allowlist_for() {
    local allow
    allow="$(allowed_for "$1")"
    if [ "$allow" = "__no_allowlist__" ]; then
        allow="$(allowed_for "${1%%/*}")"
    fi
    echo "$allow"
}

# allows <level[/file]> <module>
#     0  the module is on that source's ceiling
#     1  it is not - a layering violation
#     2  the source has no declared allowlist at all
allows() {
    local allow a
    allow="$(allowlist_for "$1")"
    [ "$allow" = "__no_allowlist__" ] && return 2
    for a in $allow $intrinsics; do
        [ "$2" = "$a" ] && return 0
    done
    return 1
}

#---------------------------------------------------------------------
# The group's own test: the decision function, exercised on the
# question the tower once answered wrongly. This proves the
# ALLOWLISTS say what they must; the bare scan below proves the
# scanner acts on them.
#---------------------------------------------------------------------

if [ "$1" = "--selftest" ]; then
    fail=0

    permits() {
        if allows "$1" "$2"; then :; else
            echo " FAIL : the import group refused '$2' at $1"
            fail=1
        fi
    }
    refuses() {
        if allows "$1" "$2"; then
            echo " FAIL : the import group permitted '$2' at $1"
            fail=1
        fi
    }

    # L0 earns carriers and the carrier fixture, and NOTHING relational.
    permits level-0-carrier chain_carriers_fixture
    permits level-0-carrier partitioned_pde_assert
    permits level-0-carrier graph_fractal
    permits level-0-carrier map_set
    refuses level-0-carrier graph_carrier            # the retired source
    # A level takes its domains from the fixture, so it builds no
    # representation and is not granted the module that makes one.
    refuses level-0-carrier map_set_representation
    # It neither carves nor asserts an embedding.
    refuses level-0-carrier map_inclusion
    refuses level-0-carrier map_label
    permits level-0-carrier iso_fortran_env
    refuses level-0-carrier chain_relations_fixture     # the C1 regression
    refuses level-0-carrier chain_algebra_fixture
    refuses level-0-carrier relation_finitary
    refuses level-0-carrier relation_binary
    refuses level-0-carrier view_directed_stored

    # L1 stands on L0's fixture and adds its own; L2's is still above it.
    permits level-1-relation chain_carriers_fixture
    permits level-1-relation chain_relations_fixture
    refuses level-1-relation chain_algebra_fixture

    # The fixtures themselves are keyed per file, and the carrier
    # fixture is a Level-0 file: carriers only.
    permits common/chain_carriers_fixture.f90 graph_fractal
    permits common/chain_carriers_fixture.f90 map_set_representation
    permits common/chain_carriers_fixture.f90 map_set
    refuses common/chain_carriers_fixture.f90 map_inclusion
    refuses common/chain_carriers_fixture.f90 map_label
    refuses common/chain_carriers_fixture.f90 relation_binary
    refuses common/partitioned_pde_assert.f90 graph_fractal

    # THE OPERATION HOLDS IDENTITY AND A COUNT, AND NOTHING ELSE.
    refuses common/shifted_laplacian_fixture.f90 map_set
    refuses common/shifted_laplacian_fixture.f90 map_set_representation
    refuses common/shifted_laplacian_fixture.f90 map_inclusion
    refuses common/shifted_laplacian_fixture.f90 map_label
    refuses common/shifted_laplacian_fixture.f90 map_set_store

    # Transport is the template's, along a part's share, and reads no
    # store: the sources that declare subobjects get the store, and the
    # fixture, which only transports, is refused it.
    refuses common/partitioned_shifted_laplacian_fixture.f90 map_set_representation
    refuses common/partitioned_shifted_laplacian_fixture.f90 map_set_store
    permits common/partitioned_shifted_laplacian_fixture.f90 transform_correspondence
    refuses common/partitioned_shifted_laplacian_fixture.f90 map_inclusion
    refuses common/partitioned_shifted_laplacian_fixture.f90 map_label
    permits level-4-graph-calculus map_set_store
    refuses level-4-graph-calculus map_inclusion
    permits level-5-field-calculus map_set_representation
    permits level-3-graph map_set_representation
    # L0-L2 take their domains from the fixture and build none.
    refuses level-1-relation map_set_representation
    refuses level-2-relation-algebra map_set_representation
    refuses level-7-minimization map_inclusion
    refuses level-7-minimization map_label
    refuses level-7-minimization map_set_store
    refuses level-9-statement map_inclusion
    refuses level-9-statement map_set_store
    # Level 8 asks only WHICH, so it is granted identity alone.
    refuses level-8-constitution map_set

    # THE TRANSFER IS EARNED, LEVEL BY LEVEL. A part's vertices are a
    # share of the whole, read from the graph; values move along it at
    # the levels that transport fields, and not at the graph-to-graph
    # level beneath. The retired names are refused everywhere so that a
    # source reaching for graph_partition_frame_representation or
    # relation_share_whole is caught rather than quietly ignored.
    permits level-5-field-calculus transform_correspondence
    permits level-6-discretization transform_correspondence
    refuses level-4-graph-calculus transform_correspondence
    refuses level-3-graph transform_correspondence
    refuses level-4-graph-calculus graph_partition_frame_representation
    refuses level-5-field-calculus graph_partition_frame_representation
    refuses common/partitioned_shifted_laplacian_fixture.f90 graph_partition_frame_representation
    refuses level-5-field-calculus relation_share_whole
    refuses level-4-graph-calculus relation_share_whole
    refuses level-3-graph relation_share_whole

    # An unclassified source fails closed rather than silently open.
    allows common/not_a_real_fixture.f90 graph_fractal
    if [ "$?" -ne 2 ]; then
        echo " FAIL : an unclassified source did not fail closed"
        fail=1
    fi

    if [ "$fail" -ne 0 ]; then
        echo "IMPORT GATE: the layering decision is wrong"
        exit 1
    fi
    echo "import group: L0 admits the carrier fixture and refuses the relation fixture"
    exit 0
fi

violation=0

for dir in "$here"/common "$here"/level-*; do
    [ -d "$dir" ] || continue
    name="$(basename "$dir")"
    sources=$(ls "$dir"/*.f90 2>/dev/null)
    [ -n "$sources" ] || continue

    for src in $sources; do
        key="$name/$(basename "$src")"
        if [ "$(allowlist_for "$key")" = "__no_allowlist__" ]; then
            echo "IMPORT GATE: $(basename "$src") in $name has no declared allowlist"
            violation=1
            continue
        fi

        uses=$(grep -ihE '^[[:space:]]*use[[:space:]]' "$src" \
               | sed -E 's/^[[:space:]]*[uU][sS][eE][[:space:]]*(,[[:space:]]*[iI][nN][tT][rR][iI][nN][sS][iI][cC][[:space:]]*::)?[[:space:]]*([a-zA-Z][a-zA-Z0-9_]*).*/\2/' \
               | tr 'A-Z' 'a-z' | sort -u)
        for mod in $uses; do
            if ! allows "$key" "$mod"; then
                echo "IMPORT GATE: $(basename "$src") in $name uses '$mod' - not on the level's allowlist"
                violation=1
            fi
        done
    done
done

if [ "$violation" -ne 0 ]; then
    echo "IMPORT GATE: the tower layering is violated"
    exit 1
fi
echo "import group: every source imports only its level and below"
