# Copyright 2020 The Manifold Authors.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# https://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

if(NOT MANIFOLD_TEST)
  return()
endif()

enable_testing()

# put fast/simple tests files first to run earlier
set(
  SOURCE_FILES
  test_main.cpp
  utils_test.cpp
  math_test.cpp
  polygon_test.cpp
  properties_test.cpp
  manifold_test.cpp
  context_test.cpp
  measurement_test.cpp
  boolean_test.cpp
  sdf_test.cpp
  smooth_test.cpp
  hull_test.cpp
  convex_decomposition_test.cpp
  samples_test.cpp
  boolean_complex_test.cpp
  cross_section_test.cpp
  cross_section_complex_test.cpp
  cross_section_offset_corpus_test.cpp
  $<$<BOOL:${MANIFOLD_CBIND}>:manifoldc_test.cpp>
  $<$<BOOL:${ASSIMP_ENABLE}>:mesh_io_test.cpp>
)

add_executable(manifold_test ${SOURCE_FILES})
target_link_libraries(
  manifold_test
  PRIVATE
    GTest::gtest_main
    manifold
    samples
    $<$<BOOL:${MANIFOLD_CBIND}>:manifoldc>
    $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
    $<$<BOOL:${ASSIMP_ENABLE}>:meshIO>
)

if(EMSCRIPTEN)
  target_link_options(
    manifold_test
    PRIVATE
      -sASSERTIONS=1
      --bind
      # https://cmake.org/cmake/help/latest/command/target_link_options.html#option-de-duplication
      "SHELL:--preload-file ${CMAKE_CURRENT_SOURCE_DIR}/models@/models"
      "SHELL:--preload-file ${CMAKE_CURRENT_SOURCE_DIR}/polygons@/polygons"
  )
endif()

target_compile_options(manifold_test PRIVATE ${MANIFOLD_FLAGS})
exportbin(manifold_test)

if(WIN32)
  # If you want to fix the DLL availability at build time, be my guest.
  add_test(NAME manifold_test COMMAND manifold_test)
else()
  # *nix users get the tests individually broken out!
  gtest_discover_tests(manifold_test)
endif()

# Flags for the b3-named test targets. Owner-approved 2026-08-03
# (AskUserQuestion popup, recorded in the campaign memory ruling list item 6);
# landed by REWORK-IMPL-PLAN R1. An exhaustive switch over a closed enum is a
# real ratchet only if a missing arm FAILS the build - a bare -Wswitch is
# tier-3 detection that a green build hides. -Werror only ever appears here
# under MANIFOLD_STRICT (default OFF), so this promotes exactly one warning and
# starts no arms race.
#
# STATED PLAINLY 2026-08-07: after the b3 subsystem was deleted, NO b3 enum and
# NO switch remains in any of the three surviving targets, so this promotion
# catches nothing today. It is kept rather than removed because it is an owner
# decision rather than a side effect, it costs nothing, and the three binaries
# it covers are the operator's own tests, which will grow switches over
# Manifold::Error and friends. If a later lane wants B3_FLAGS gone, that is a
# build decision to take to the owner, not a cleanup.
#
# The same flag is on the `manifold` library target (src/CMakeLists.txt), where
# it does still have closed enums to guard.
# MSVC keeps today's behaviour; this campaign is built and gated on GCC/Clang,
# and inventing an untested /we spelling would be surface with no consumer.
set(B3_FLAGS ${MANIFOLD_FLAGS})
if(NOT MSVC)
  list(APPEND B3_FLAGS -Werror=switch)
endif()

add_executable(b3_cap_numeric_test b3_cap_numeric_test.cpp)
target_link_libraries(
  b3_cap_numeric_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_cap_numeric_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_cap_numeric_test)

add_executable(b3_output_oracle_test b3_output_oracle_test.cpp)
target_link_libraries(
  b3_output_oracle_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_output_oracle_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_output_oracle_test)

# THE ONE-COINCIDENT-PLANE WITNESS. Its own binary because it PINS TWO
# FAILURES: linking it into a green target would make that target red. See the
# file header.
add_executable(b3_reflex_dissect_test b3_reflex_dissect_test.cpp)
target_link_libraries(
  b3_reflex_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_reflex_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_reflex_dissect_test)

# THE WRONG-SOLID WITNESS. Its own binary for the same reason as the one above:
# it PINS FOUR FAILURES, one of them a solid published as resolved. See the
# file header.
add_executable(b3_ring_dissect_test b3_ring_dissect_test.cpp)
target_link_libraries(
  b3_ring_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_ring_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_ring_dissect_test)

# The ordinary-suite gate for the flush ring's 24 proper orientations. This is
# a separate one-purpose binary so it can be run whole and unfiltered.
add_executable(b3_ring_orientation_gate_test b3_ring_orientation_gate_test.cpp)
target_link_libraries(
  b3_ring_orientation_gate_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_ring_orientation_gate_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_ring_orientation_gate_test)

# THE SIDE QUERY'S EVIDENCE, landed before anything is wired into the operator.
# Its own binary for the same reason as the two dissections above - it PINS TWO
# FAILURES, the encased cube and the straddle - and because the query it
# measures is TEST-LOCAL: nothing in `src/` calls it, deliberately. See the file
# header.
add_executable(b3_side_winding_test b3_side_winding_test.cpp)
target_link_libraries(
  b3_side_winding_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_side_winding_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_side_winding_test)

# LANE SCAFFOLDING - cru-samefacing-dissect. Prints what the operator raises on
# the same-facing ulpladder cluster arm and its one-ulp control; grades nothing.
add_executable(b3_samefacing_dissect_test b3_samefacing_dissect_test.cpp)
target_link_libraries(
  b3_samefacing_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_samefacing_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_samefacing_dissect_test)

# LANE SCAFFOLDING - cru-claude-fusearm. Reads the emitted surface of the
# widemantissa `fuse` arm beside its untilted control - shells, the shared
# face's census in the output, and per-shell Euler characteristic.
add_executable(b3_fusearm_dissect_test b3_fusearm_dissect_test.cpp)
target_link_libraries(
  b3_fusearm_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_fusearm_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_fusearm_dissect_test)

add_executable(b3_nanfallback_witness_test b3_nanfallback_witness_test.cpp)
target_link_libraries(
  b3_nanfallback_witness_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_nanfallback_witness_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_nanfallback_witness_test)

# The reduced rounded-coordinate tunnel witness and its same-facing control.
# The control is a named gate; the witness is an open negative pin in the same
# focused binary.
add_executable(b3_tunnel_pose_test b3_tunnel_pose_test.cpp)
target_link_libraries(
  b3_tunnel_pose_test
  PRIVATE GTest::gtest_main manifold samples $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_tunnel_pose_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_tunnel_pose_test)

add_executable(b3_morecontrols_test b3_morecontrols_test.cpp)
target_link_libraries(
  b3_morecontrols_test
  PRIVATE GTest::gtest_main manifold samples $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_morecontrols_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_morecontrols_test)

# The coplanar flood fill's witness: a tilted flat facet of more than one
# triangle, at the wide-mantissa family's own four widths with b12 as control.
add_executable(b3_facetnormal_dissect_test b3_facetnormal_dissect_test.cpp)
target_link_libraries(
  b3_facetnormal_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_facetnormal_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_facetnormal_dissect_test)

# LANE SCAFFOLDING - cru-claude-retess. Prints the crossing rows and the odd
# face pairs on the retessellation control pair `dyadic.112` /
# `retess.dyadic.112.s1`. See the file header.
add_executable(b3_retess_dissect_test b3_retess_dissect_test.cpp)
target_link_libraries(
  b3_retess_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_retess_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_retess_dissect_test)

# LANE SCAFFOLDING - cru-ulpladder-dissect. Asks whether `BuildSheetIndex`'s
# degree-3 exact-zero sheet test manufactures a nonzero on the ladder's cluster
# arm, and whether the anchor moves if it did. See the file header.
add_executable(b3_ulpladder_dissect_test b3_ulpladder_dissect_test.cpp)
target_link_libraries(
  b3_ulpladder_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_ulpladder_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_ulpladder_dissect_test)

# LANE SCAFFOLDING - cru-notch-step. Prints what the operator raises on
# `reflex.notch.6` and its one-step control `reflex.notch.5`.
add_executable(b3_notch_dissect_test b3_notch_dissect_test.cpp)
target_link_libraries(
  b3_notch_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_notch_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_notch_dissect_test)

# LANE SCAFFOLDING - cru-mirror-step. Prints what the operator raises on
# `reflex.mirror.23` and its one-step control `reflex.mirror.24`.
add_executable(b3_mirror_dissect_test b3_mirror_dissect_test.cpp)
target_link_libraries(
  b3_mirror_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_mirror_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_mirror_dissect_test)

# THE REFLEX-CREASE WITNESS - cru-notch-second. `reflex.notch.11` fails
# `kFacePairSegmentParity` where `reflex.notch.10`, one step away in `z`,
# resolves at the truth. See the file header for why it is NOT the two-sided
# winding class.
add_executable(b3_notch2_dissect_test b3_notch2_dissect_test.cpp)
target_link_libraries(
  b3_notch2_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_notch2_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_notch2_dissect_test)

# THE THIRD REFLEX CAUSE - cru-notch-third. See the file header.
add_executable(b3_notch3_dissect_test b3_notch3_dissect_test.cpp)
target_link_libraries(
  b3_notch3_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_notch3_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_notch3_dissect_test)

# THE FOURTH REFLEX CAUSE - cru-notch-fourth. See the file header.
add_executable(b3_notch4_dissect_test b3_notch4_dissect_test.cpp)
target_link_libraries(
  b3_notch4_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_notch4_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_notch4_dissect_test)

# THE FIFTH AND SIXTH REFLEX CAUSES - cru-notch-fifth. See the file header.
add_executable(b3_notch5_dissect_test b3_notch5_dissect_test.cpp)
target_link_libraries(
  b3_notch5_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_notch5_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_notch5_dissect_test)

# THE DYADIC SCREEN - cru-dyadic-first. See the file header.
add_executable(b3_dyadic_dissect_test b3_dyadic_dissect_test.cpp)
# `samples` is here for the same reason it is on b3_remove_overlaps3_test: this
# binary carries `DyadicFirst.Sweep`, which is the WHOLE-ledger sweep and so has
# to include the `sample` pose family (test/b3_sample_poses.h). It covered 1,770
# of the ledger's 1,796 rows until 2026-08-15, and the 26 it missed were the
# ones a material-check fix moved.
target_link_libraries(
  b3_dyadic_dissect_test
  PRIVATE
    GTest::gtest_main
    manifold
    samples
    $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_dyadic_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_dyadic_dissect_test)

# THE FAR-SOLID LOCALITY WITNESS. A solid that resolves on its own must still
# resolve when an unrelated solid sits far away: the answer is a property of
# the geometry, not of where it happens to land in the arrangement's numbering.
# `FarSolidLocality.ADisjointFarAwaySolidDoesNotChangeTheseAnswers` is RED on
# purpose and is the ONLY thing that grades this class - see the file header.
# `RemoveOverlaps3.ADisjointFarAwaySolidDoesNotChangeTheAnswer` states the same
# property and passes, because its witness has no tied runs to reorder.
add_executable(b3_far_solid_locality_test b3_far_solid_locality_test.cpp)
target_link_libraries(
  b3_far_solid_locality_test
  PRIVATE
    GTest::gtest_main
    manifold
    samples
    $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_far_solid_locality_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_far_solid_locality_test)

# THE CLIP-END IDENTITY WITNESS - cru-clipend-ulp. See the file header.
add_executable(b3_clipend_dissect_test b3_clipend_dissect_test.cpp)
target_link_libraries(
  b3_clipend_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_clipend_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_clipend_dissect_test)

# THE POINT-CONTACT DELIVERY WITNESS - cru-parity-premise. See the file header.
add_executable(b3_pointcontact_delivery_test b3_pointcontact_delivery_test.cpp)
target_link_libraries(
  b3_pointcontact_delivery_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_pointcontact_delivery_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_pointcontact_delivery_test)

# LANE SCAFFOLDING - cru-cone-design. Measures the cone criterion against the
# shipped delivery on the overhang witness. See the file header.
add_executable(b3_cone_criterion_test b3_cone_criterion_test.cpp)
target_link_libraries(
  b3_cone_criterion_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_cone_criterion_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_cone_criterion_test)

# LANE SCAFFOLDING - cru-star-probe. STAR-OWNERSHIP-DESIGN.md step 7.1: the
# per-direction winding formula measured against the shipped PointWinding, with
# NO consumer in src/. See the file header.
add_executable(b3_star_winding_test b3_star_winding_test.cpp)
target_link_libraries(
  b3_star_winding_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_star_winding_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_star_winding_test)

add_executable(b3_remove_overlaps3_test b3_remove_overlaps3_test.cpp)
# `samples` is here for the `sample` pose family (test/b3_sample_poses.h): its
# parts are BOOLEAN OUTPUT, which is the only way this suite gets an input with
# a mesh edge in the interior of a face without going through Manifold::Refine
# and its rounding.
target_link_libraries(
  b3_remove_overlaps3_test
  PRIVATE
    GTest::gtest_main
    manifold
    samples
    $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_remove_overlaps3_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_remove_overlaps3_test)

# THE PRE-CLEANUP BAR. Its own binary, and it has to be: it defines
# `Manifold::Impl::RemoveDegenerates` so the dynamic linker binds this
# executable's copy ahead of the library's (ordinary ELF interposition, and the
# reason `CMAKE_DL_LIBS` is here - the real one is reached with
# `dlsym(RTLD_NEXT, ...)`). That is process-wide, so it must not be linked into
# a binary whose other tests expect the stock cleanup. See the file header for
# why this route rather than an operator edit.
add_executable(b3_precleanup_audit_test b3_precleanup_audit_test.cpp)
target_link_libraries(
  b3_precleanup_audit_test
  PRIVATE
    GTest::gtest_main
    manifold
    samples
    ${CMAKE_DL_LIBS}
    $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_precleanup_audit_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_precleanup_audit_test)

# THE TWIN HUNTER. Its own target because its full sweep is minutes long and
# must not ride along with the operator's own tests; what runs on a gate is the
# handful of pinned poses in the same file, and the sweep is env-gated inside
# it. See the file header.
add_executable(b3_twin_hunter_test b3_twin_hunter_test.cpp)
target_link_libraries(
  b3_twin_hunter_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_twin_hunter_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_twin_hunter_test)

add_executable(face_successor_order_test face_successor_order_test.cpp)
target_link_libraries(
  face_successor_order_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(face_successor_order_test PRIVATE ${MANIFOLD_FLAGS})
gtest_discover_tests(face_successor_order_test)

add_executable(new_edge_key_order_test new_edge_key_order_test.cpp)
target_link_libraries(
  new_edge_key_order_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(new_edge_key_order_test PRIVATE ${MANIFOLD_FLAGS})
gtest_discover_tests(new_edge_key_order_test)

add_executable(boolean3_byte_identity_test boolean3_byte_identity_test.cpp)
target_link_libraries(
  boolean3_byte_identity_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(boolean3_byte_identity_test PRIVATE ${MANIFOLD_FLAGS})
gtest_discover_tests(boolean3_byte_identity_test)

if(MANIFOLD_FUZZ)
  fuzztest_setup_fuzzing_flags()
  add_executable(polygon_fuzz polygon_fuzz.cpp)
  target_link_libraries(polygon_fuzz PUBLIC manifold)
  link_fuzztest(polygon_fuzz)
  gtest_discover_tests(polygon_fuzz)

  add_executable(manifold_fuzz manifold_fuzz.cpp)
  target_link_libraries(manifold_fuzz PUBLIC manifold)
  link_fuzztest(manifold_fuzz)
  gtest_discover_tests(manifold_fuzz)
endif()

# THE SILENT DISAGREEMENT - cru-strip-disagree. Two shared-rim stacking poses
# where release publishes `resolved` on a doubled coplanar sheet. See the file
# header.
add_executable(b3_stackstrip_dissect_test b3_stackstrip_dissect_test.cpp)
target_link_libraries(
  b3_stackstrip_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_stackstrip_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_stackstrip_dissect_test)

# THE LEVEL DISAGREEMENT AT AN IN-PLANE STAR - cru-notch8-level. See the file
# header.
add_executable(b3_notch8_dissect_test b3_notch8_dissect_test.cpp)
target_link_libraries(
  b3_notch8_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_notch8_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_notch8_dissect_test)

# WHY A SOURCE VERTEX'S TWO SIDES CAN DIFFER BY TWO - cru-edgestep-question.
# See the file header.
add_executable(b3_edgestep_dissect_test b3_edgestep_dissect_test.cpp)
target_link_libraries(
  b3_edgestep_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_edgestep_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_edgestep_dissect_test)

# WHAT IS LEFT IN THE REFLEX FAMILY, AND WHETHER IT NEEDS THE WINDING REBUILD -
# cru-reflex-screen. See the file header.
add_executable(b3_reflexscreen_dissect_test b3_reflexscreen_dissect_test.cpp)
target_link_libraries(
  b3_reflexscreen_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_reflexscreen_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_reflexscreen_dissect_test)

# THE COLLINEAR FAN EDGE AT A SAME-FACING COINCIDENCE, GRADED -
# cru-reflex-screen2. See the file header.
add_executable(b3_reflexscreen2_dissect_test b3_reflexscreen2_dissect_test.cpp)
target_link_libraries(
  b3_reflexscreen2_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_reflexscreen2_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_reflexscreen2_dissect_test)

# ONE SOLID, TWO ANSWERS - THE REFLEX POINT-REFLECTION TWINS - cru-reflex-step.
# See the file header.
add_executable(b3_reflexstep_dissect_test b3_reflexstep_dissect_test.cpp)
target_link_libraries(
  b3_reflexstep_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_reflexstep_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_reflexstep_dissect_test)

# THE TANGENCY - A DIAGONAL THAT TOUCHES THE DEAD REGION AT ONE POINT INSTEAD OF
# CROSSING IT - cru-butt-diag. See the file header.
add_executable(b3_tangency_dissect_test b3_tangency_dissect_test.cpp)
target_link_libraries(
  b3_tangency_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_tangency_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_tangency_dissect_test)

# THE ASSERT-ONLY VERDICT SPLIT - cru-claude-assertsplit. The two poses that
# resolve at their exact truth in Release and in DEBUG/no-assert and raise
# `PairUp`'s start/end BALANCE assertion under MANIFOLD_ASSERT, plus the two
# controls that reach the same branch with the same values and are correct
# there. See the file header.
add_executable(b3_assertsplit_dissect_test b3_assertsplit_dissect_test.cpp)
target_link_libraries(
  b3_assertsplit_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_assertsplit_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_assertsplit_dissect_test)

# THE FRAME FALSIFIER, MADE PERMANENT - cru-v2-stage1, Stage 1 of
# `COPLANAR-ADJUDICATION-DESIGN-V2.md`. See the file header, which also states
# what the instrument cannot see.
add_executable(b3_frame_falsifier_test b3_frame_falsifier_test.cpp)
target_link_libraries(
  b3_frame_falsifier_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_frame_falsifier_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_frame_falsifier_test)

# WHAT IS LEFT OF THE REFLEX TWIN AFTER THE SAME-FACING CHORD ARM - the
# ANTI-FACING MUTUAL OVERHANG - cru-antifacing-overhang. See the file header.
add_executable(b3_antifacing_dissect_test b3_antifacing_dissect_test.cpp)
target_link_libraries(
  b3_antifacing_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_antifacing_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_antifacing_dissect_test)

add_executable(b3_bothends_dissect_test b3_bothends_dissect_test.cpp)
target_link_libraries(
  b3_bothends_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_bothends_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_bothends_dissect_test)

add_executable(b3_grazedelivery_dissect_test b3_grazedelivery_dissect_test.cpp)
target_link_libraries(
  b3_grazedelivery_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_grazedelivery_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_grazedelivery_dissect_test)

# THE SMALLEST FAILING WITNESS AND ITS CONTROL - `cru-claude-twocubes`,
# committed on the owner's explicit instruction. ONE OF ITS TESTS IS RED and is
# meant to be; see the file header.
add_executable(b3_twocubes_dissect_test b3_twocubes_dissect_test.cpp)
target_link_libraries(
  b3_twocubes_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_twocubes_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_twocubes_dissect_test)

# MANY FLUSH-TOUCHING PARTS IN ONE MESH - `cru-claude-brickwall`. The ladder is
# env-gated (`B3_BRICK=1`) and SKIPS otherwise; see the file header.
add_executable(b3_brickwall_dissect_test b3_brickwall_dissect_test.cpp)
target_link_libraries(
  b3_brickwall_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_brickwall_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_brickwall_dissect_test)

# THE JOIN ROUTE AND THE LEVEL OF THE ONE-PASS OPERATOR. Every grade is exact
# and boolean-free (`b3_exact_cells.h`); see the file header.
add_executable(b3_join_dissect_test b3_join_dissect_test.cpp)
target_link_libraries(
  b3_join_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_join_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_join_dissect_test)

# A SOLID THAT TOUCHES ITSELF ALONG AN EDGE - `cru-claude-edgetouch`.
add_executable(b3_edgetouch_dissect_test b3_edgetouch_dissect_test.cpp)
target_link_libraries(
  b3_edgetouch_dissect_test
  PRIVATE
    GTest::gtest_main
    manifold
    ${CMAKE_DL_LIBS}
    $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_edgetouch_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_edgetouch_dissect_test)

# THE MINIMAL REPRODUCING INPUT AND THE SEARCH THAT FOUND IT -
# `cru-claude-minrepro`. Selects a witness by fewest crossings among the
# ledger's failing poses, then pins the reduced shape that still refuses.
add_executable(b3_minrepro_dissect_test b3_minrepro_dissect_test.cpp)
# `samples` for the same reason `b3_dyadic_dissect_test` carries it: the search
# walks the WHOLE ledger, so it has to include the `sample` pose family
# (test/b3_sample_poses.h).
target_link_libraries(
  b3_minrepro_dissect_test
  PRIVATE
    GTest::gtest_main
    manifold
    samples
    $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_minrepro_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_minrepro_dissect_test)

# THE SEGMENT HALF OF AN EDGE-EDGE INCIDENCE - `cru-claude-edgerec`. Grades
# `CollinearSourceEdgeOverlaps`, which has no `src/` caller, against an
# exhaustive search over each input's own coordinates.
add_executable(b3_edgeoverlap_dissect_test b3_edgeoverlap_dissect_test.cpp)
target_link_libraries(
  b3_edgeoverlap_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_edgeoverlap_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_edgeoverlap_dissect_test)

# AN IMMERSED SHELL CARRYING AN EXACTLY COINCIDENT STACK - `cru-claude-nowitness2`.
# Supplies the one combination `boolean_result.cpp`'s walk-seed comment says the
# corpus does not contain, and grades the operator on it.
add_executable(b3_immersedstack_dissect_test b3_immersedstack_dissect_test.cpp)
target_link_libraries(
  b3_immersedstack_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_immersedstack_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_immersedstack_dissect_test)

# CAN A GEOMETRIC CLAIM BE MADE PRE-WINDING - `cru-claude-prewinding`. Grades
# `BuildSheetIndex`'s `outward[k]`, the SIGN of a winding-weighted integral used
# as a local orientation fact, against an exact `+Z` ray count on the committed
# immersed shell and on an apex-height sweep of the same generator.
add_executable(b3_prewinding_dissect_test b3_prewinding_dissect_test.cpp)
target_link_libraries(
  b3_prewinding_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_prewinding_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_prewinding_dissect_test)

# THE SAFE PAIR'S THIRD GAP - `cru-claude-pairgaps`. Its own binary because it
# was committed as a FAILURE: an exact touching vertex whose kernel rows miss
# its bits. Green since `cru-claude-cornerweld` and gated by name
# (`pairgaps-third`). See the file header.
add_executable(b3_pairgaps_dissect_test b3_pairgaps_dissect_test.cpp)
target_link_libraries(
  b3_pairgaps_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_pairgaps_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_pairgaps_dissect_test)

# AN IN-PLANE CUT END THAT ROUNDS ONTO ITS OWN EDGE'S ENDPOINT -
# `cru-claude-flatedge`. The bits and the clip disagree there; see the file
# header. Gated by name (`flat-edge`).
add_executable(b3_flatedge_dissect_test b3_flatedge_dissect_test.cpp)
target_link_libraries(
  b3_flatedge_dissect_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_flatedge_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_flatedge_dissect_test)

# THE REMAINING COMPUTED-AGAINST-STORED BIT TESTS - `cru-claude-bitcheck`. Each
# fixture puts a computed point on a stored vertex's bits where the input says
# it is a different point; see the file header. Gated by name (`bit-check`).
add_executable(b3_bitcheck_dissect_test b3_bitcheck_dissect_test.cpp)
target_link_libraries(
  b3_bitcheck_dissect_test
  PRIVATE GTest::gtest_main manifold samples $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_bitcheck_dissect_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_bitcheck_dissect_test)

# ONE-PART GRADING READOUT (rethink branch). Prints a table, never fails. Only
# the poses in OnePartRegression are a gate.
add_executable(b3_onepart_grading_test b3_onepart_grading_test.cpp)
target_link_libraries(
  b3_onepart_grading_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_onepart_grading_test PRIVATE ${B3_FLAGS})
add_test(
  NAME OnePartRegression
  COMMAND b3_onepart_grading_test --gtest_filter=OnePartRegression.*
)

# Small shapes for RemoveOverlapsPerPlane.
add_executable(b3_per_plane_test b3_per_plane_test.cpp)
target_link_libraries(
  b3_per_plane_test
  PRIVATE GTest::gtest_main manifold $<$<BOOL:${MANIFOLD_PAR}>:TBB::tbb>
)
target_compile_options(b3_per_plane_test PRIVATE ${B3_FLAGS})
gtest_discover_tests(b3_per_plane_test)
