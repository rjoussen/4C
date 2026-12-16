// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_material_step_reduction_request.hpp"

#include "4C_comm_mpi_utils.hpp"
#include "4C_unittest_utils_assertions_test.hpp"
#include "4C_utils_exceptions.hpp"

#include <mpi.h>

#include <functional>
#include <string>
#include <tuple>

namespace
{
  using namespace FourC;
  using namespace FourC::Core::Mat::StepReduction;

  void request_reduction_on_rank_1(const std::string& reason)
  {
    if (Core::Communication::my_mpi_rank(MPI_COMM_WORLD) == 1) request_or_throw_error(reason);
  }

  void synchronize_without_request()
  {
    run_and_synchronize_requests(MPI_COMM_WORLD, [] {});
  }

  void synchronize_with_request()
  {
    run_and_synchronize_requests(
        MPI_COMM_WORLD, [] { request_reduction_on_rank_1("rank 1 requested."); });
  }

  TEST(MaterialStepReductionRequest, NoRequestReturnsFalse)
  {
    const bool request_detected =
        run_and_detect_synchronized_request(true, [] { synchronize_without_request(); });

    EXPECT_FALSE(request_detected);
  }

  TEST(MaterialStepReductionRequest, RequestOnOneRankAbortsOperationOnEveryRank)
  {
    bool second_region_entered = false;
    bool operation_continued = false;
    const bool request_detected = run_and_detect_synchronized_request(true,
        [&]
        {
          run_and_synchronize_requests(
              MPI_COMM_WORLD, [] { request_reduction_on_rank_1("rank 1 requested."); });
          run_and_synchronize_requests(MPI_COMM_WORLD, [&] { second_region_entered = true; });
          operation_continued = true;
        });

    // all still hold on every rank
    EXPECT_TRUE(request_detected);
    EXPECT_FALSE(second_region_entered);
    EXPECT_FALSE(operation_continued);
  }

  TEST(MaterialStepReductionRequest, RequestOnEveryRankIsDetected)
  {
    const bool request_detected = run_and_detect_synchronized_request(true,
        []
        {
          run_and_synchronize_requests(
              MPI_COMM_WORLD, [] { request_or_throw_error("all ranks requested."); });
        });

    EXPECT_TRUE(request_detected);
  }

  TEST(MaterialStepReductionRequest, RequestInLaterSynchronizationRegionIsDetected)
  {
    const bool request_detected = run_and_detect_synchronized_request(true,
        []
        {
          synchronize_without_request();
          run_and_synchronize_requests(
              MPI_COMM_WORLD, [] { request_reduction_on_rank_1("rank 1 requested."); });
        });

    EXPECT_TRUE(request_detected);
  }

  TEST(MaterialStepReductionRequest, RequestOutsideSynchronizationRegionThrows)
  {
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(std::ignore = run_and_detect_synchronized_request(true,
                                         [] { request_or_throw_error("all ranks requested."); }),
        Core::Exception,
        "A material requested step reduction in an evaluation path that does not support "
        "it.\nRun the synchronized element/material evaluation through "
        "Core::Mat::StepReduction::run_and_synchronize_requests().\nReason:\nall ranks "
        "requested.\n");
  }

  TEST(MaterialStepReductionRequest, RequestOutsideDetectionRegionThrows)
  {
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(
        {
          run_and_synchronize_requests(
              MPI_COMM_WORLD, [] { request_or_throw_error("all ranks requested."); });
        },
        Core::Exception,
        "A material requested step reduction but the calling algorithm does not support it.\n"
        "Run the operation through "
        "Core::Mat::StepReduction::run_and_detect_synchronized_request().\n"
        "Reason:\nall ranks requested.");

    // A synchronization region outside a detection region is allowed if no request is made.
    EXPECT_NO_THROW(synchronize_without_request());
  }

  TEST(MaterialStepReductionRequest, RequestInDisabledDetectionRegionThrows)
  {
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(std::ignore = run_and_detect_synchronized_request(false,
                                         []
                                         {
                                           run_and_synchronize_requests(MPI_COMM_WORLD, []
                                               { request_or_throw_error("all ranks requested."); });
                                         }),
        Core::Exception,
        "A material requested step reduction, but the calling algorithm disabled handling of these "
        "requests.\nReason:\nall ranks requested.");

    // The diagnostic uses the detailed reason if given.
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(
        std::ignore = run_and_detect_synchronized_request(false,
            []
            {
              run_and_synchronize_requests(MPI_COMM_WORLD,
                  [] { request_or_throw_error("short reason.", "detailed reason on all ranks."); });
            }),
        Core::Exception, "Reason:\ndetailed reason on all ranks.");
  }

  TEST(MaterialStepReductionRequest, NestedDetectionHandlesOnlyItsOwnRequests)
  {
    bool inner_request_detected = false;
    bool outer_operation_continued = false;
    const bool outer_request_detected = run_and_detect_synchronized_request(true,
        [&]
        {
          inner_request_detected =
              run_and_detect_synchronized_request(true, synchronize_with_request);
          outer_operation_continued = true;
          // the outer detection is active again
          synchronize_with_request();
        });

    EXPECT_TRUE(inner_request_detected);
    EXPECT_TRUE(outer_operation_continued);
    EXPECT_TRUE(outer_request_detected);
  }

  TEST(MaterialStepReductionRequest, EnabledDetectionInsideDisabledDetection)
  {
    const auto request_on_all_ranks = []
    {
      run_and_synchronize_requests(
          MPI_COMM_WORLD, [] { request_or_throw_error("all ranks requested."); });
    };

    FOUR_C_EXPECT_THROW_WITH_MESSAGE(
        std::ignore = run_and_detect_synchronized_request(false,
            [&]
            {
              EXPECT_TRUE(run_and_detect_synchronized_request(true, request_on_all_ranks));
              // requests are disabled again after the nested detection
              request_on_all_ranks();
            }),
        Core::Exception, "disabled handling of these requests");
  }

  TEST(MaterialStepReductionRequest, EscalatedRequestIsDetectedByOuterDetection)
  {
    const bool outer_request_detected = run_and_detect_synchronized_request(true,
        []
        {
          if (run_and_detect_synchronized_request(true, synchronize_with_request))
            escalate_synchronized_request("inner reduction failed.");
        });

    EXPECT_TRUE(outer_request_detected);
  }

  TEST(MaterialStepReductionRequest, EscalationWithoutEnabledDetectionThrows)
  {
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(escalate_synchronized_request("inner reduction failed."),
        Core::Exception, "Reason:\ninner reduction failed.");
  }

  TEST(MaterialStepReductionRequest, InvalidCallsInsideSynchronizationThrow)
  {
    const auto run_synchronized = [](const std::function<void()>& evaluation)
    {
      std::ignore = run_and_detect_synchronized_request(
          true, [&] { run_and_synchronize_requests(MPI_COMM_WORLD, evaluation); });
    };
    const auto detect = [] { std::ignore = run_and_detect_synchronized_request(true, [] {}); };
    const auto escalate = [] { escalate_synchronized_request("called by a material."); };

    FOUR_C_EXPECT_THROW_WITH_MESSAGE(run_synchronized(synchronize_without_request), Core::Exception,
        "Nested Core::Mat::StepReduction::run_and_synchronize_requests() calls are not "
        "supported");
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(
        run_synchronized(detect), Core::Exception, "must not be called inside");
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(
        run_synchronized(escalate), Core::Exception, "must not be called inside");
  }

  TEST(MaterialStepReductionRequest, UnrelatedExceptionPropagatesAndResetsRegions)
  {
    // The exception must be thrown on all ranks: a rank throwing alone would skip the
    // synchronization collective, leaving the other ranks blocked in it. Since the test catches the
    // exception instead of aborting, this would deadlock.
    FOUR_C_EXPECT_THROW_WITH_MESSAGE(std::ignore = run_and_detect_synchronized_request(true,
                                         []
                                         {
                                           run_and_synchronize_requests(MPI_COMM_WORLD, []
                                               { FOUR_C_THROW("unrelated evaluation exception"); });
                                         }),
        Core::Exception, "unrelated evaluation exception");

    // A following operation can still enter a request-detection region because the state was reset
    // after the exception.
    EXPECT_FALSE(run_and_detect_synchronized_request(true, synchronize_without_request));
  }
}  // namespace
