// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_MATERIAL_STEP_REDUCTION_REQUEST_HPP
#define FOUR_C_MATERIAL_STEP_REDUCTION_REQUEST_HPP

#include "4C_config.hpp"

#include <mpi.h>

#include <functional>
#include <optional>
#include <string>

FOUR_C_NAMESPACE_OPEN

namespace Core::Mat::StepReduction
{

  /*!
   * \brief Request a retry of the current step with a smaller step size.
   *
   * Materials can call this when the current state cannot be evaluated reliably, but a smaller
   * step may make the next attempt valid. This function always throws and does not return.
   *
   * A valid request is only made inside a \ref run_and_synchronize_requests() call nested in an
   * enabled \ref run_and_detect_synchronized_request() call. If called outside such a context, this
   * function throws a regular \ref Core::Exception instead, including the provided \p reason.
   *
   * @param reason Short diagnostic text explaining why the material requests a smaller step.
   * @param detailed_reason Optionally, a longer diagnostic error message that is printed instead of
   * \p reason in case the time-step request is invalid. If not given, \p reason is used.
   */
  [[noreturn]] void request_or_throw_error(
      const std::string& reason, const std::optional<std::string>& detailed_reason = std::nullopt);

  /*!
   * \brief Run \p evaluation and synchronize rank-local material step-reduction requests.
   *
   * If called inside an enabled \ref run_and_detect_synchronized_request(), this function allows
   * material code to make valid \ref request_or_throw_error() calls inside \p evaluation. If at
   * least one rank does so, the request is synchronized over \p comm and signaled to the enclosing
   * \ref run_and_detect_synchronized_request() call.
   *
   * Calling this function outside an enabled \ref run_and_detect_synchronized_request() call is
   * valid but does not enable valid \ref request_or_throw_error() calls and will not enter a
   * collective.
   *
   * @note Use this around the smallest evaluation region that may call material code and is
   * entered by every rank in \p comm.
   *
   * @note Only material step-reduction requests are synchronized here. Other exceptions
   * propagate unchanged.
   *
   * @warning Inside an enabled \ref run_and_detect_synchronized_request(), this function ends with
   * an MPI collective. A rank that calls \ref request_or_throw_error() leaves \p evaluation early
   * and continues directly with that collective. To avoid deadlocks:
   * - \p evaluation must not contain an MPI collective itself, since
   *   requesting ranks might skip it.
   * - Unrelated exceptions that leave \p evaluation on only some ranks must
   *   terminate the program. Catching them further up and continuing leads to a deadlock.
   *
   * @param comm Communicator over which rank-local requests are synchronized.
   * @param evaluation Evaluation function that may call rank-local material code.
   */
  void run_and_synchronize_requests(MPI_Comm comm, const std::function<void()>& evaluation);

  /*!
   * \brief Run \p operation and detect synchronized material step-reduction requests.
   *
   * The \p operation may contain calls to \ref run_and_synchronize_requests(). If material code
   * requests step reduction in any such call, the synchronized request is detected here and
   * this function returns \c true. If no material requests step reduction, the operation
   * completes normally and this function returns \c false. If \p enabled is \c false, material
   * requests produce a diagnostic error instead. Exceptions unrelated to material step
   * reduction propagate unchanged.
   *
   * Calls can be nested, e.g., a line search inside a time step. The innermost call then decides
   * how requests are handled: if it is enabled, it detects them, and the enclosing calls do not
   * notice.
   *
   * @note Use this function around algorithmic steps that may reach material code, at a level that
   * can decide that the current step is reduced and retried.
   *
   * @param enable_requests Whether the calling algorithm is configured to allow material
   * step-reduction requests. This should be an input parameter of that algorithm.
   * @param operation Algorithmic operation in which synchronized requests should be detected.
   * @return \c true if step reduction was requested, otherwise \c false.
   */
  [[nodiscard]] bool run_and_detect_synchronized_request(
      bool enable_requests, const std::function<void()>& operation);

  /*!
   * \brief Pass a step reduction on to the enclosing \ref run_and_detect_synchronized_request().
   *
   * An algorithm that handles requests itself, e.g., a line search, can call this if reducing its
   * own step did not help. The enclosing algorithm then detects a request and can reduce its step,
   * e.g., the time step. This function always throws and does not return. If there is no enclosing
   * enabled \ref run_and_detect_synchronized_request() call, it throws a regular
   * \ref Core::Exception including the provided \p reason.
   *
   * @warning All ranks must call this function together, outside of
   * \ref run_and_synchronize_requests(), since no further synchronization takes place.
   *
   * @param reason Short diagnostic text explaining why the step reduction is passed on.
   */
  [[noreturn]] void escalate_synchronized_request(const std::string& reason);

}  // namespace Core::Mat::StepReduction

FOUR_C_NAMESPACE_CLOSE

#endif
