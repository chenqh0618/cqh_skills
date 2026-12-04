# Copyright 2026 Google LLC
# Modified for the cqh_skills Codex port of Scientific Literature 1.1.0.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Shared utilities for paper fetching."""

import asyncio
from collections.abc import Sequence
import os
from pathlib import Path
import sys
from typing import Any, Final

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "runtime"))
import codex_model

# Referrer for all polite HTTP clients.
REFERER: Final[str] = 'https://github.com/google-deepmind/science-skills/'

# Disallowed strings, used to filter landing page URLs.
# Scraping PMC is disallowed and generally not useful.
DISALLOWED_LANDING: Final[tuple[str, ...]] = ('europepmc', 'pmc.ncbi')

llm_available = codex_model.available


def call_llm(prompt: str) -> str:
  return codex_model.generate(prompt, os.environ.get("PAPER_FINDER_MODEL", "inherit"))


async def gather_with_progress(
    tasks: Sequence[asyncio.Task],
    *,
    interval: float = 10.0,
) -> list[Any]:
  """Gathers asyncio tasks while printing progress every `interval` seconds.

  Allows the LLM to give clearer progress updates to the user.

  Args:
    tasks: The tasks to gather.
    interval: The interval in seconds to print progress.

  Returns:
    The task results, minus any exceptions (which are logged).
  """

  async def _report_progress():
    while True:
      await asyncio.sleep(interval)
      completed = sum(t.done() for t in tasks)
      print(f'{completed}/{len(tasks)} tasks complete')

  reporter = asyncio.create_task(_report_progress())
  try:
    raw_results = await asyncio.gather(*tasks, return_exceptions=True)
  finally:
    reporter.cancel()
    try:
      await reporter
    except asyncio.CancelledError:
      pass

  errors = [r for r in raw_results if isinstance(r, BaseException)]
  if errors:
    print(f'{len(errors)}/{len(raw_results)} tasks failed:')
    for e in errors:
      print(f'  {type(e).__name__}: {e}')

  return [r for r in raw_results if not isinstance(r, BaseException)]
