// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_comm_remote_evaluation.hpp"

#include "4C_comm_mpi_utils.hpp"

#include <utility>
#include <vector>

namespace
{
  using namespace FourC;

  TEST(AnswerOnProcessorsTest, AnswersEachRequestOnItsProcessor)
  {
    const MPI_Comm comm = MPI_COMM_WORLD;
    const int num_processors = Core::Communication::num_mpi_ranks(comm);
    const int my_rank = Core::Communication::my_mpi_rank(comm);

    // rank r sends r + 1 requests, the i-th to rank (r + i) mod n, with data (r, i); rank 0 sends
    // one to itself
    using Request = std::pair<int, int>;
    std::vector<Core::Communication::RemoteRequest<Request>> requests;
    for (int i = 0; i <= my_rank; ++i)
      requests.push_back({.processor = (my_rank + i) % num_processors, .data = {my_rank, i}});

    // the answer names the answering processor and doubles the data
    using Answer = std::vector<int>;
    const std::vector<Answer> answers = Core::Communication::answer_on_processors(comm, requests,
        [&](const Request& request) -> Answer
        { return {my_rank, 2 * request.first, 2 * request.second}; });

    ASSERT_EQ(answers.size(), requests.size());
    for (int i = 0; i <= my_rank; ++i)
      EXPECT_EQ(answers[i], (Answer{(my_rank + i) % num_processors, 2 * my_rank, 2 * i}));
  }
}  // namespace
