// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_COMM_REMOTE_EVALUATION_HPP
#define FOUR_C_COMM_REMOTE_EVALUATION_HPP

#include "4C_config.hpp"

#include "4C_comm_exporter.hpp"
#include "4C_comm_mpi_utils.hpp"
#include "4C_linalg_map.hpp"
#include "4C_linalg_utils_densematrix_communication.hpp"

#include <mpi.h>

#include <concepts>
#include <map>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::Communication
{
  //! A request to another processor
  template <typename Request>
  struct RemoteRequest
  {
    int processor;
    Request data;
  };

  /*!
   * @brief Answer requests on the processors they are addressed to
   *
   * Evaluates data owned by other processors (e.g., element states at a point) without
   * redistributing it. Collective.
   *
   * @param comm Communicator
   * @param requests Requests of this processor
   * @param answer Answer to a request, called on the processor it is addressed to
   * @return Answers to the requests of this processor, in their order
   */
  template <typename Request, std::invocable<const Request&> AnswerFunction,
      typename Answer = std::remove_cvref_t<std::invoke_result_t<AnswerFunction, const Request&>>>
    requires Packable<Request> && Unpackable<Request> && std::default_initializable<Request> &&
             Packable<Answer> && Unpackable<Answer> && std::default_initializable<Answer>
  std::vector<Answer> answer_on_processors(MPI_Comm comm,
      const std::vector<RemoteRequest<Request>>& requests, const AnswerFunction& answer)
  {
    const int num_processors = num_mpi_ranks(comm);
    const int my_rank = my_mpi_rank(comm);

    // unique ids: numbered consecutively over the processors
    const std::vector<int> counts = all_gather(static_cast<int>(requests.size()), comm);
    const int offset = std::accumulate(counts.begin(), counts.begin() + my_rank, 0);

    std::vector<int> request_ids(requests.size());
    std::vector<std::vector<int>> ids_to_processors(num_processors);
    std::map<int, Request> data;
    for (std::size_t i = 0; i < requests.size(); ++i)
    {
      request_ids[i] = offset + static_cast<int>(i);
      ids_to_processors[requests[i].processor].push_back(request_ids[i]);
      data[request_ids[i]] = requests[i].data;
    }

    // each processor learns the ids of the requests addressed to it
    std::vector<int> received_ids;
    Core::LinAlg::all_to_all_communication(comm, ids_to_processors, received_ids);

    const Core::LinAlg::Map request_map(
        -1, static_cast<int>(request_ids.size()), request_ids.data(), 0, comm);
    const Core::LinAlg::Map received_map(
        -1, static_cast<int>(received_ids.size()), received_ids.data(), 0, comm);

    Exporter(request_map, received_map, comm).do_export(data);

    std::map<int, Answer> answers;
    for (const auto& [id, request] : data) answers[id] = answer(request);

    Exporter(received_map, request_map, comm).do_export(answers);

    std::vector<Answer> result(requests.size());
    for (std::size_t i = 0; i < requests.size(); ++i)
      result[i] = std::move(answers.at(request_ids[i]));
    return result;
  }
}  // namespace Core::Communication

FOUR_C_NAMESPACE_CLOSE

#endif
