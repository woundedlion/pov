/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the PolyForm Noncommercial License 1.0.0
 */
#pragma once

/** @file
 * @brief Pipeline sink test cases and fixtures. */

#include "core/render/pipeline_ref.h"
#include "tests/filter/context.h"

namespace hs_test::filter_tests {

// ============================================================================
// Pipeline sink + get<T>()
// ============================================================================

/** @brief Records flushes of a history-free replacing terminal. */
struct ReplacingTerminalWithoutHistory : Filter::Is2D {
  /// Ends the pipeline.
  static constexpr bool is_terminal = true;
  /// Replaces the previous frame.
  static constexpr bool terminal_replaces = true;
  int flushes = 0;         ///< Flush count.
  float last_alpha = 0.0f; ///< Most recent flush opacity.
  /** @brief Records a frame flush.
   * @param alpha Frame opacity. */
  void flush(Canvas &, float alpha) {
    ++flushes;
    last_alpha = alpha;
  }
};

/** @brief A replacing terminal flushes even with no history-bearing stage. */
inline void test_replacing_terminal_without_history_flushes() {
  StubEffect effect(32, 16);
  Canvas canvas(effect);
  Pipeline<32, 16, ReplacingTerminalWithoutHistory> pipeline;
  const auto &terminal = pipeline.get<ReplacingTerminalWithoutHistory>();
  static_assert(!decltype(pipeline)::has_history);
  (void)pipeline.begin_frame(canvas, 0.25f);
  HS_EXPECT_EQ(terminal.flushes, 1);
  HS_EXPECT_EQ(terminal.last_alpha, 0.25f);
  (void)pipeline.begin_frame(canvas, 0.75f);
  HS_EXPECT_EQ(terminal.flushes, 2);
  HS_EXPECT_EQ(terminal.last_alpha, 0.75f);
}

/**
 * @brief Pins bare sink dimensionality and replacing-terminal concept surface.
 */
inline void test_pipeline_sink_and_terminal_concept_surface() {
  HS_EXPECT_TRUE((Pipeline<32, 32>::is_2d));
  HS_EXPECT_FALSE((Pipeline<32, 32>::is_terminal));
  using Terminal = Pipeline<32, 32, Filter::Pixel::Feedback<32, 32>>;
  using NonTerminal = Pipeline<32, 32, Filter::Screen::AntiAlias<32, 32>>;
  using Prepared =
      std::remove_reference_t<decltype(std::declval<Terminal &>().begin_frame(
          std::declval<Canvas &>(), 1.0f))>;
  static_assert(Terminal::is_terminal);
  static_assert(!NonTerminal::is_terminal);
  static_assert(!RawFramePlotter<Terminal>);
  static_assert(!RawTimedPlotter<Terminal>);
  using TimedTerminal = Pipeline<32, 32, Filter::Screen::AntiAlias<32, 32>,
                                 Filter::Pixel::Feedback<32, 32>>;
  static_assert(TimedTerminal::column_taps_ready);
  static_assert(!RawTimedPlotter<TimedTerminal>);
  static_assert(!TerminalFlusher<Terminal>);
  static_assert(!TerminalFlusher<Filter::Pixel::Feedback<32, 32>>);
  using RetrievedFeedback = std::remove_reference_t<
      decltype(std::declval<Terminal &>()
                   .template get<Filter::Pixel::Feedback<32, 32>>())>;
  static_assert(!TerminalFlusher<RetrievedFeedback>);
  static_assert(ReplacementFrameStarter<Terminal>);
  static_assert(std::is_empty_v<Prepared>);
  static_assert(Filter::PipelineFoldSurface<Prepared>);
  static_assert(RawFramePlotter<Prepared>);
  static_assert(RawTimedPlotter<Prepared>);
  static_assert(!TerminalFlusher<Prepared>);
  static_assert(!ReplacementFrameStarter<Prepared>);
  static_assert(RawFramePlotter<NonTerminal>);
  static_assert(RawTimedPlotter<NonTerminal>);
  static_assert(!ReplacementFrameStarter<NonTerminal>);
  using Direct = Filter::Screen::DirectAntiAliasSink<32, 32>;
  static_assert(!std::is_constructible_v<PipelineRef, Direct &>);
  static_assert(
      !std::is_constructible_v<PipelineRef, Direct &, Spacetime::Timed>);
  static_assert(std::is_constructible_v<PipelineRef, Direct &, Canvas &>);
  static_assert(std::is_constructible_v<PipelineRef, Direct &, Canvas &,
                                        Spacetime::Timed>);
}

/**
 * @brief Verifies get<T>() resolves each composed filter to the correctly-typed
 *        base subobject, for both the head node and tail nodes, in const and
 *        non-const pipelines.
 */
inline void test_pipeline_get_returns_correct_filter() {
  constexpr int W = 32, H = 32;
  using AA = Filter::Screen::AntiAlias<W, H>;
  using CS = Filter::Pixel::ChromaticShift<W>;
  using Blur = Filter::Screen::Blur<W, H>;

  Pipeline<W, H, AA, Blur, CS> pipe(AA{}, Blur{1.0f}, CS{});

  Blur &bl = pipe.get<Blur>();
  CS &cs = pipe.get<CS>();

  static_assert(std::is_same_v<decltype(pipe.get<AA>()), AA &>,
                "get<AA>() returns AA&");
  static_assert(std::is_same_v<decltype(pipe.get<Blur>()), Blur &>,
                "get<Blur>() returns Blur&");
  static_assert(std::is_same_v<decltype(pipe.get<CS>()), CS &>,
                "get<CS>() returns CS&");

  static_assert(!std::is_convertible_v<Pipeline<W, H, AA, Blur, CS> &, AA &>);
  static_assert(!std::is_convertible_v<Pipeline<W, H, Blur, CS> &, Blur &>);
  static_assert(!std::is_convertible_v<Pipeline<W, H, CS> &, CS &>);
  HS_EXPECT_TRUE(static_cast<const void *>(&bl) !=
                 static_cast<const void *>(&cs));

  const Pipeline<W, H, AA, Blur, CS> &cpipe = pipe;
  const Blur &cbl = cpipe.get<Blur>();
  HS_EXPECT_TRUE(&cbl == &bl);

  const char *pipe_begin = reinterpret_cast<const char *>(&pipe);
  auto in_pipe = [&](const void *p) {
    const char *q = static_cast<const char *>(p);
    return q >= pipe_begin && q < pipe_begin + sizeof(pipe);
  };
  HS_EXPECT_TRUE(in_pipe(&pipe.get<AA>()));
  HS_EXPECT_TRUE(in_pipe(&bl));
  HS_EXPECT_TRUE(in_pipe(&cs));

  // An identity kernel on the pipeline's own Blur leaves the source pixel and
  // its green fringe copy; the constructed factor-1 kernel would spread both.
  bl.update(0.0f);
  StubEffect fx(W, H);
  {
    Canvas c(fx);
    pipe.plot(c, 10.0f, 10.0f, Pixel(0, 40000, 0), 0.0f, 1.0f);
  }
  fx.advance_display();
  HS_EXPECT_EQ(count_lit_canvas(fx), size_t{2});

  // get<T>() on an absent stage is a hard compile error, not SFINAE-detectable.
  using Absent = Filter::Pixel::Feedback<W, H>;

  // A duplicated stage type makes get<T>() ambiguous.
  static_assert(Pipeline<W, H, AA, Blur, CS>::stage_count<Blur> == 1);
  static_assert(Pipeline<W, H, AA, Blur, CS>::stage_count<Absent> == 0);
  static_assert(Pipeline<W, H, Blur, Blur, CS>::stage_count<Blur> == 2);
  using Suffix = Pipeline<W, H, CS>;
  using Stack = Pipeline<W, H, AA, Blur, CS>;
  using Extended = Pipeline<W, H, Filter::World::Hole, AA, Blur, CS>;
  static_assert(
      std::is_same_v<decltype(std::declval<Stack &>().template after<Blur>()),
                     Suffix &>);
  static_assert(std::is_same_v<
                decltype(std::declval<Extended &>().template after<Blur>()),
                Suffix &>);
}

} // namespace hs_test::filter_tests
