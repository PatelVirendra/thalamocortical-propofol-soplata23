# Project Rules & Customizations

## Compute Heavy Task Execution
- NEVER run multiple compute-heavy tasks in parallel (on CPU or GPU).
- Always ensure only ONE compute-heavy simulation/optimization task is running at any given time.
- If code edits or modifications are made, ALWAYS kill all relevant previous running tasks first before launching a fresh task.
