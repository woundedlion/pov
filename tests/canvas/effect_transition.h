/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Effect transition test cases and fixtures. */

#include "tests/canvas/context.h"

namespace hs_test::canvas_tests {

// Effect transition controller state and adapter outcomes.

/** @brief Controllable adapter for effect-transition state-machine cases. */
struct TransitionAdapter : hs::EffectTransitionAdapter {
  /// Result of preflight validation.
  hs::EffectTransitionStatus preflight_status = hs::EffectTransitionStatus::OK;
  /// Result of constructing the incoming effect.
  hs::EffectTransitionStatus construct_status = hs::EffectTransitionStatus::OK;
  /// Result of importing the handoff state.
  hs::EffectTransitionStatus handoff_status = hs::EffectTransitionStatus::OK;
  /// Result of preparing the incoming frame.
  hs::EffectTransitionStatus prepare_status = hs::EffectTransitionStatus::OK;
  /// Result of restoring the outgoing effect.
  hs::EffectTransitionStatus restore_status = hs::EffectTransitionStatus::OK;
  /// Result of preparing the restored frame.
  hs::EffectTransitionStatus restore_prepare_status =
      hs::EffectTransitionStatus::OK;
  /// Restore capability advertised at preflight.
  hs::EffectRestoreCapability capability =
      hs::EffectRestoreCapability::EXACT_STATE;
  /// Output envelope values in order of receipt.
  std::vector<float> envelopes;
  /// Whether the presentation fence has completed.
  bool fenced = false;
  /// Whether the outgoing effect was destroyed.
  bool destroyed = false;
  /// Whether the outgoing frame was published.
  bool outgoing_published = false;
  /// Whether the incoming frame was published.
  bool incoming_published = false;
  /// Whether the restored frame was published.
  bool restored_published = false;
  /// Whether the new effect identity was committed.
  bool committed = false;
  /// Identity supplied at commit.
  std::string_view committed_effect_id;
  /// Identity supplied at construction.
  std::string_view constructed_effect_id;
  /// Visit position supplied in the last restore token.
  uint32_t restored_visit_position = 0;
  /// Whether the clear failsafe was entered.
  bool failsafe = false;
  /// Status supplied on entry to the failsafe.
  hs::EffectTransitionStatus failsafe_reason = hs::EffectTransitionStatus::OK;
  /// Number of preflight calls.
  int preflights = 0;
  /// Number of restore calls.
  int restores = 0;
  /// Number of calls to destroy an incoming effect.
  int discards = 0;
  /// State received during the handoff.
  hs::EffectHandoffState imported_handoff;

  /** @brief Records preflight and fills the outgoing restore token.
   * @param outgoing Token describing the outgoing effect.
   * @return Configured preflight status. */
  hs::EffectTransitionStatus
  preflight(const hs::EffectTransitionRequest &,
            hs::EffectRestoreToken &outgoing) override {
    ++preflights;
    outgoing.effect_id = "outgoing";
    outgoing.visit_position = static_cast<uint32_t>(preflights);
    outgoing.capability = capability;
    return preflight_status;
  }
  /** @brief Records an output envelope value.
   * @param value Envelope multiplier. */
  void set_output_envelope(float value) override { envelopes.push_back(value); }
  /** @brief Reports the presentation fence state.
   * @return Whether the fence has completed. */
  bool presentation_complete() const override { return fenced; }
  /// Records publication after the output envelope reaches zero.
  void publish_outgoing_frame() override {
    HS_EXPECT_MIN_SIZE_OR_RETURN(envelopes, 1);
    HS_EXPECT_EQ(envelopes.back(), 0.0f);
    outgoing_published = true;
  }
  /// Verifies publication preceded teardown and records destruction.
  void destroy_outgoing() override {
    HS_EXPECT_TRUE(outgoing_published);
    destroyed = true;
  }
  /** @brief Records the requested incoming effect identity.
   * @param request Incoming effect request.
   * @return Configured construction status. */
  hs::EffectTransitionStatus
  construct_incoming(const hs::EffectTransitionRequest &request) override {
    constructed_effect_id = request.effect_id;
    return construct_status;
  }
  /** @brief Records the imported handoff state.
   * @param state State passed to the incoming effect.
   * @return Configured handoff status. */
  hs::EffectTransitionStatus
  import_handoff(const hs::EffectHandoffState &state) override {
    imported_handoff = state;
    return handoff_status;
  }
  /** @brief Simulates preparation of the incoming frame.
   * @return Configured preparation status. */
  hs::EffectTransitionStatus prepare_incoming_frame() override {
    return prepare_status;
  }
  /// Records publication of the incoming frame.
  void publish_incoming_frame() override { incoming_published = true; }
  /** @brief Records the committed effect identity.
   * @param request Committed effect request. */
  void commit_identity(const hs::EffectTransitionRequest &request) override {
    committed = true;
    committed_effect_id = request.effect_id;
  }
  /// Counts an incoming effect discard.
  void destroy_incoming() override { ++discards; }
  /** @brief Records a restore attempt and the restored visit position.
   * @param token Restore state for the outgoing effect.
   * @return Configured restore status. */
  hs::EffectTransitionStatus
  restore_outgoing(const hs::EffectRestoreToken &token) override {
    ++restores;
    restored_visit_position = token.visit_position;
    return restore_status;
  }
  /** @brief Simulates preparation of the restored frame.
   * @return Configured restore-frame preparation status. */
  hs::EffectTransitionStatus prepare_restore_frame() override {
    return restore_prepare_status;
  }
  /// Records publication of the restored frame.
  void publish_restore_frame() override { restored_published = true; }
  /** @brief Records entry to the clear failsafe.
   * @param reason Status that triggered the failsafe. */
  void enter_clear_failsafe(hs::EffectTransitionStatus reason) override {
    failsafe_reason = reason;
    failsafe = true;
  }
};

/** @brief Fenced teardown commits after the incoming frame publishes. */
inline void test_effect_transition_fenced_commit() {
  TransitionAdapter adapter;
  hs::EffectTransitionController controller(adapter);
  const hs::EffectTransitionRequest REQUEST{
      "kaleidoscope-smooth", "coupled-grid", hs::EffectTransitionOrigin::MANUAL,
      2};
  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::OK);
  controller.tick();
  const size_t envelopes_before_refusal = adapter.envelopes.size();
  adapter.preflight_status = hs::EffectTransitionStatus::RESOURCE_REJECTED;
  const hs::EffectTransitionRequest REFUSED{
      "alien-brain", "alien-brain", hs::EffectTransitionOrigin::MANUAL, 1};
  HS_EXPECT_EQ(controller.request(REFUSED),
               hs::EffectTransitionStatus::RESOURCE_REJECTED);
  HS_EXPECT_EQ(adapter.envelopes.size(), envelopes_before_refusal);
  adapter.preflight_status = hs::EffectTransitionStatus::OK;
  controller.tick();
  controller.tick();
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 4);
  HS_EXPECT_EQ(adapter.envelopes[1], 1.0f);
  HS_EXPECT_EQ(adapter.envelopes[2], 0.5f);
  HS_EXPECT_EQ(adapter.envelopes[3], 0.0f);
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::CLEAR_PRESENTED);
  controller.tick();
  HS_EXPECT_TRUE(adapter.outgoing_published);
  HS_EXPECT_FALSE(adapter.destroyed);
  adapter.fenced = true;
  controller.tick();
  HS_EXPECT_TRUE(adapter.destroyed);
  controller.tick();
  controller.tick();
  controller.tick();
  HS_EXPECT_TRUE(adapter.incoming_published);
  HS_EXPECT_FALSE(adapter.committed);
  controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::COMMIT_READY);
  controller.tick();
  HS_EXPECT_TRUE(adapter.committed);
  HS_EXPECT_EQ(adapter.committed_effect_id,
               std::string_view(REQUEST.effect_id));
  controller.tick();
  controller.tick();
  controller.tick();
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 3);
  HS_EXPECT_EQ(adapter.envelopes[adapter.envelopes.size() - 3], 0.0f);
  HS_EXPECT_EQ(adapter.envelopes[adapter.envelopes.size() - 2], 0.5f);
  HS_EXPECT_EQ(adapter.envelopes.back(), 1.0f);
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::STEADY_IN);
  const size_t second_start = adapter.envelopes.size();
  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::OK);
  HS_EXPECT_EQ(adapter.envelopes.back(), 1.0f);
  controller.tick();
  controller.tick();
  controller.tick();
  HS_EXPECT_SIZE_OR_RETURN(adapter.envelopes, second_start + 4);
  HS_EXPECT_EQ(adapter.envelopes[second_start + 1], 1.0f);
  HS_EXPECT_EQ(adapter.envelopes[second_start + 2], 0.5f);
  HS_EXPECT_EQ(adapter.envelopes[second_start + 3], 0.0f);
}

/** @brief Hidden and restored frames wait at the presentation fence. The
 * incoming effect imports the latest handoff. */
inline void test_effect_transition_fences_hold() {
  for (bool restoring : {false, true}) {
    for (bool replacement : {false, true}) {
      TransitionAdapter adapter;
      adapter.fenced = true;
      if (restoring)
        adapter.prepare_status =
            hs::EffectTransitionStatus::FIRST_FRAME_REJECTED;
      hs::EffectTransitionController controller(adapter);
      const hs::EffectTransitionRequest REQUEST{
          "alien-brain", "alien-brain", hs::EffectTransitionOrigin::MANUAL, 1};
      const hs::EffectHandoffState FIRST{2, 1.25f, 2.5f, 17};
      const hs::EffectHandoffState SECOND{3, 3.25f, 4.5f, 29};
      HS_EXPECT_EQ(controller.request(REQUEST, FIRST),
                   hs::EffectTransitionStatus::OK);
      if (replacement) {
        controller.tick();
        HS_EXPECT_EQ(controller.request(REQUEST, SECOND),
                     hs::EffectTransitionStatus::OK);
      }
      const auto target =
          restoring ? hs::EffectTransitionState::RESTORE_FRAME_READY
                    : hs::EffectTransitionState::HIDDEN_FRAME_PRESENTED;
      for (int step = 0; step < 20 && controller.current_state() != target;
           ++step)
        controller.tick();
      HS_EXPECT_EQ(controller.current_state(), target);
      const auto &expected = replacement ? SECOND : FIRST;
      HS_EXPECT_EQ(adapter.imported_handoff.schema_version,
                   expected.schema_version);
      HS_EXPECT_EQ(adapter.imported_handoff.projection_clock,
                   expected.projection_clock);
      HS_EXPECT_EQ(adapter.imported_handoff.palette_clock,
                   expected.palette_clock);
      HS_EXPECT_EQ(adapter.imported_handoff.choreography_position,
                   expected.choreography_position);
      adapter.fenced = false;
      const size_t envelopes = adapter.envelopes.size();
      for (int step = 0; step < 4; ++step) {
        controller.tick();
        HS_EXPECT_EQ(controller.current_state(), target);
        HS_EXPECT_FALSE(adapter.committed);
        HS_EXPECT_EQ(adapter.envelopes.size(), envelopes);
      }
      adapter.fenced = true;
      controller.tick();
      HS_EXPECT_EQ(controller.current_state(),
                   restoring ? hs::EffectTransitionState::FADING_BACK
                             : hs::EffectTransitionState::COMMIT_READY);
    }
  }
}

/** @brief Replacement requests preserve pause and fade back after rollback. */
inline void test_effect_transition_replacement_pause_and_restore() {
  TransitionAdapter adapter;
  hs::EffectTransitionController controller(adapter);
  hs::EffectTransitionRequest first{"alien-brain", "alien-brain",
                                    hs::EffectTransitionOrigin::AUTOMATIC, 2};
  HS_EXPECT_EQ(controller.request(first), hs::EffectTransitionStatus::OK);
  controller.tick();
  const size_t pre_replacement_envelopes = adapter.envelopes.size();
  first.effect_id = "kaleidoscope-hex-bright";
  HS_EXPECT_EQ(controller.request(first), hs::EffectTransitionStatus::OK);
  // Replacing the destination mid-fade writes no envelope of its own: the fade
  // carries on down from where it stood instead of snapping back to full.
  HS_EXPECT_EQ(adapter.envelopes.size(), pre_replacement_envelopes);
  HS_EXPECT_EQ(adapter.preflights, 2);
  controller.set_paused(true);
  const size_t envelope_count = adapter.envelopes.size();
  controller.tick();
  HS_EXPECT_EQ(adapter.envelopes.size(), envelope_count);
  controller.set_paused(false);
  controller.tick();
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_EQ(adapter.envelopes.back(), 0.5f);
  controller.tick();
  controller.tick();
  adapter.fenced = true;
  controller.tick();
  adapter.construct_status = hs::EffectTransitionStatus::RESOURCE_REJECTED;
  controller.tick();
  HS_EXPECT_EQ(adapter.constructed_effect_id,
               std::string_view(first.effect_id));
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::RESTORING_OUT);
  controller.tick();
  HS_EXPECT_TRUE(adapter.restored_published);
  HS_EXPECT_EQ(adapter.restored_visit_position, 2u);
  controller.tick();
  controller.tick();
  controller.tick();
  controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::STEADY_OUT);
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 3);
  HS_EXPECT_EQ(adapter.envelopes[adapter.envelopes.size() - 3], 0.0f);
  HS_EXPECT_EQ(adapter.envelopes[adapter.envelopes.size() - 2], 0.5f);
  HS_EXPECT_EQ(adapter.envelopes.back(), 1.0f);
}

/** @brief A shorter replacement preserves completed fade progress. */
inline void test_effect_transition_shorter_replacement_preserves_progress() {
  TransitionAdapter adapter;
  hs::EffectTransitionController controller(adapter);
  const hs::EffectTransitionRequest INITIAL{
      "alien-brain", "alien-brain", hs::EffectTransitionOrigin::AUTOMATIC, 60};
  HS_EXPECT_EQ(controller.request(INITIAL), hs::EffectTransitionStatus::OK);
  for (int i = 0; i < 55; ++i)
    controller.tick();
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_NEAR(adapter.envelopes.back(), 0.1f, 1e-6f);

  const hs::EffectTransitionRequest REPLACEMENT{
      "kaleidoscope-hex-bright", "kaleidoscope-hex-bright",
      hs::EffectTransitionOrigin::AUTOMATIC, 1};
  HS_EXPECT_EQ(controller.request(REPLACEMENT), hs::EffectTransitionStatus::OK);
  controller.tick();
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_EQ(adapter.envelopes.back(), 0.0f);
}

/** @brief Lengthening a fade preserves progress and never brightens the output. */
inline void test_effect_transition_longer_replacement_preserves_progress() {
  TransitionAdapter adapter;
  hs::EffectTransitionController controller(adapter);
  const hs::EffectTransitionRequest INITIAL{
      "alien-brain", "alien-brain", hs::EffectTransitionOrigin::AUTOMATIC, 60};
  HS_EXPECT_EQ(controller.request(INITIAL), hs::EffectTransitionStatus::OK);
  for (int i = 0; i < INITIAL.fade_ticks / 2; ++i)
    controller.tick();
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  const float before = adapter.envelopes.back();

  const hs::EffectTransitionRequest REPLACEMENT{
      "kaleidoscope-hex-bright", "kaleidoscope-hex-bright",
      hs::EffectTransitionOrigin::AUTOMATIC, 120};
  HS_EXPECT_EQ(controller.request(REPLACEMENT), hs::EffectTransitionStatus::OK);
  controller.tick();
  HS_EXPECT_LE(adapter.envelopes.back(), before);
  HS_EXPECT_NEAR(adapter.envelopes.back(), before,
                 1.0f / INITIAL.fade_ticks + 1e-6f);
  for (int i = 0; i < REPLACEMENT.fade_ticks && adapter.envelopes.back() > 0.0f;
       ++i) {
    const float previous = adapter.envelopes.back();
    controller.tick();
    HS_EXPECT_LE(adapter.envelopes.back(), previous);
  }
  HS_EXPECT_EQ(adapter.envelopes.back(), 0.0f);
}

/** @brief A failed transition without a restorable effect allows a failsafe retry. */
inline void test_effect_transition_failsafe_retry() {
  TransitionAdapter adapter;
  adapter.capability = hs::EffectRestoreCapability::NONE;
  adapter.fenced = true;
  adapter.construct_status = hs::EffectTransitionStatus::RESOURCE_REJECTED;
  hs::EffectTransitionController controller(adapter);
  const hs::EffectTransitionRequest REQUEST{
      "alien-brain", "alien-brain", hs::EffectTransitionOrigin::AUTOMATIC, 1};
  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::OK);
  for (int i = 0; i < 5; ++i)
    controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::CLEAR_FAILSAFE);
  HS_EXPECT_EQ(controller.failure(),
               hs::EffectTransitionStatus::RESTORE_REJECTED);
  HS_EXPECT_EQ(adapter.restores, 0);
  HS_EXPECT_EQ(adapter.discards, 1);
  HS_EXPECT_TRUE(adapter.failsafe);
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_EQ(adapter.envelopes.back(), 0.0f);

  // a preflight advertising a restorable outgoing cannot resurrect one
  adapter.capability = hs::EffectRestoreCapability::EXACT_STATE;
  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::OK);
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::CONSTRUCTING);
  controller.tick();
  controller.tick();
  HS_EXPECT_EQ(adapter.restores, 0);
  HS_EXPECT_EQ(adapter.discards, 2);
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::CLEAR_FAILSAFE);

  adapter.construct_status = hs::EffectTransitionStatus::OK;
  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::OK);
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::CONSTRUCTING);
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_EQ(adapter.envelopes.back(), 0.0f);
  for (int i = 0; i < 7; ++i)
    controller.tick();
  HS_EXPECT_TRUE(adapter.committed);
  HS_EXPECT_TRUE(adapter.incoming_published);
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::STEADY_IN);
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_EQ(adapter.envelopes.back(), 1.0f);
}

/** @brief Refused requests leave the active transition unchanged. */
inline void test_effect_transition_refusal_branches() {
  TransitionAdapter adapter;
  hs::EffectTransitionController controller(adapter);
  const hs::EffectTransitionRequest REQUEST{
      "alien-brain", "alien-brain", hs::EffectTransitionOrigin::AUTOMATIC, 1};

  hs::EffectTransitionRequest malformed = REQUEST;
  malformed.effect_id = "";
  HS_EXPECT_EQ(controller.request(malformed),
               hs::EffectTransitionStatus::UNAVAILABLE);
  malformed = REQUEST;
  malformed.fade_ticks = 0;
  HS_EXPECT_EQ(controller.request(malformed),
               hs::EffectTransitionStatus::UNAVAILABLE);
  HS_EXPECT_EQ(adapter.preflights, 0);

  adapter.preflight_status = hs::EffectTransitionStatus::INVALID_RESTORE;
  HS_EXPECT_EQ(controller.request(REQUEST),
               hs::EffectTransitionStatus::INVALID_RESTORE);
  HS_EXPECT_EQ(adapter.preflights, 1);
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::STEADY_OUT);
  HS_EXPECT_TRUE(adapter.envelopes.empty());
  adapter.preflight_status = hs::EffectTransitionStatus::OK;

  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::OK);
  controller.tick();
  controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::CLEAR_PRESENTED);
  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::BUSY);
  HS_EXPECT_EQ(adapter.preflights, 2);

  adapter.fenced = true;
  adapter.handoff_status = hs::EffectTransitionStatus::INVALID_HANDOFF;
  controller.tick();
  controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::PREPARING_FIRST_FRAME);
  controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::RESTORING_OUT);
  HS_EXPECT_EQ(controller.failure(),
               hs::EffectTransitionStatus::INVALID_HANDOFF);
  HS_EXPECT_EQ(adapter.discards, 1);
  HS_EXPECT_FALSE(adapter.incoming_published);
  controller.tick();
  HS_EXPECT_EQ(adapter.restores, 1);
  HS_EXPECT_TRUE(adapter.restored_published);
  controller.tick();
  controller.tick();
  controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::STEADY_OUT);
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_EQ(adapter.envelopes.back(), 1.0f);
  HS_EXPECT_FALSE(adapter.committed);
  HS_EXPECT_EQ(controller.failure(),
               hs::EffectTransitionStatus::INVALID_HANDOFF);

  adapter.handoff_status = hs::EffectTransitionStatus::OK;
  adapter.prepare_status = hs::EffectTransitionStatus::FIRST_FRAME_REJECTED;
  adapter.restore_status = hs::EffectTransitionStatus::INVALID_RESTORE;
  adapter.restored_published = false;
  HS_EXPECT_EQ(controller.request(REQUEST), hs::EffectTransitionStatus::OK);
  HS_EXPECT_EQ(controller.failure(), hs::EffectTransitionStatus::OK);
  for (int i = 0; i < 5; ++i)
    controller.tick();
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::RESTORING_OUT);
  HS_EXPECT_EQ(controller.failure(),
               hs::EffectTransitionStatus::FIRST_FRAME_REJECTED);
  HS_EXPECT_EQ(adapter.discards, 2);
  controller.tick();
  HS_EXPECT_EQ(adapter.restores, 2);
  HS_EXPECT_FALSE(adapter.restored_published);
  HS_EXPECT_TRUE(adapter.failsafe);
  HS_EXPECT_EQ(adapter.failsafe_reason, controller.failure());
  HS_EXPECT_EQ(controller.current_state(),
               hs::EffectTransitionState::CLEAR_FAILSAFE);
  HS_EXPECT_EQ(controller.failure(),
               hs::EffectTransitionStatus::INVALID_RESTORE);
  HS_EXPECT_MIN_SIZE_OR_RETURN(adapter.envelopes, 1);
  HS_EXPECT_EQ(adapter.envelopes.back(), 0.0f);

  TransitionAdapter frame;
  frame.fenced = true;
  frame.prepare_status = hs::EffectTransitionStatus::FIRST_FRAME_REJECTED;
  frame.restore_prepare_status = hs::EffectTransitionStatus::RESTORE_REJECTED;
  hs::EffectTransitionController second(frame);
  HS_EXPECT_EQ(second.request(REQUEST), hs::EffectTransitionStatus::OK);
  for (int i = 0; i < 6; ++i)
    second.tick();
  HS_EXPECT_EQ(frame.discards, 1);
  HS_EXPECT_EQ(frame.restores, 1);
  HS_EXPECT_FALSE(frame.restored_published);
  HS_EXPECT_TRUE(frame.failsafe);
  HS_EXPECT_EQ(frame.failsafe_reason, second.failure());
  HS_EXPECT_EQ(second.current_state(),
               hs::EffectTransitionState::CLEAR_FAILSAFE);
  HS_EXPECT_EQ(second.failure(), hs::EffectTransitionStatus::RESTORE_REJECTED);
  HS_EXPECT_MIN_SIZE_OR_RETURN(frame.envelopes, 1);
  HS_EXPECT_EQ(frame.envelopes.back(), 0.0f);
}

} // namespace hs_test::canvas_tests
