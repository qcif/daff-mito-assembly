---
name: execute
description: Execute a task from the ./tasks directory
---

Read ./tasks/$1_*.md and carry out the specified task.

**Before starting**
- Prompt the user if `git status` shows a lot of uncommitted
  changes - they should probably be committed before starting.
- Consider whether the task has unmet preconditions, or whether it should be
  deferred until another task is complete.
- Check tasks/todo.md for any items relating to the task, and flag them for
  inclusion in the brief if they are not already represented there.
- Create a git worktree to do the work, so you don't clobber other agents
  working in parallel.
- Write the task ID to tasks/active.md (main branch) so that `main` has a record
  of this open branch. Format:
  `- XX_task_name branch:branch_name worktree:.claude/worktrees/tree_name`

**When executing the task**
- If anything is unclear, stop and ask for clarification in the task.
- If the task requires the use of a tool or library, ensure that a container is
  available for it. Run the container with docker to confirm that the tool
  works as expected, and that inputs, outputs and arguments are as expected.
  This should be light-touch, and could be as simple as running the tool's
  --help command.
- Deviations from the task brief require approval from the user before
  proceeding.
- As the task progresses, write any outcomes to the bottom of the task file in
  an "Outcomes" section, especially any deviations from the task definition, or
  any new information that comes to light.
- Code comments should state the purpose of the code plainly, in a line or
  two. Do not narrate the task number, the investigation that led to the
  code, or background rationale in the comment — that belongs in the task
  file's Outcomes section and the commit message, which `git blame` can
  always recover.
- Use sonnet agent(s) at your discretion for procedural tasks that shouldn't
  require complex reasoning.

**Review**
- For changes that result in UI changes (workflow report), render a report for
  the user to review. Try to render one of mito-plastid only, unless both really
  need to be reviewed. Present the report as a file:// URL so it can be easily
  opened in the browser.

**Task completion**
- When the task is complete, ensure that any checklists in the task file are
  checked off, and move the task file to ./tasks/completed/.
- Ensure that any markdown links to the task file are updated to point to the
  new location in ./tasks/completed/.
- If task execution resulted in new tasks being created, write them to
  ./tasks/todo.md.
- If modifying spec, do not create markdown links to task files, just say
  "task nn_task_name". This prevents broken links when tasks are moved or
  renamed.
- Commit your changes to the worktree and prompt the user to merge into main.
- When it's merged, remove your entry from tasks/active.md
