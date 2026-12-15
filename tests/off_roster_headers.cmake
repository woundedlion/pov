# Test headers no HS_TEST_MODULE_LIST row reaches: helper headers included
# mid-module, and entry points a standalone tool binary runs. An entry must
# still be included by some source under tests/ or tools/.

set(HS_OFF_ROSTER_HEADER_NAMES
  "branch_configs.h"
  "color_test_util.h"
  "composed_frame_fixture.h"
  "composed_chain_fixture.h"
  "conway_test_util.h"
  "fd_capture_util.h"
  "feedback_style_fixture.h"
  "hd107s_test_util.h"
  "json_test_util.h"
  "shader_chain_fixture.h"
  "probe_test_util.h"
  "mesh_test_util.h"
  "mindsplatter_whitebox.h"
  "pixel_test_util.h"
  "pole_geometry_test_util.h"
  "pov_tiling_test_util.h"
  "prepared_face_test_access.h"
  "reaction_graph_oracle.h"
  "test_fixture.h"
  "test_h_offset_renorm.h"
  "test_harness.h"
  "test_pole_wrap.h"
  "test_radial_surface.h"
  "test_radial_surface_mask.h"
  "test_render_hashes.h"
  "test_shapeshifter_surface.h"
  "temporal_oracle.h"
  "vec_test_util.h"
  "volume_reference.h")
