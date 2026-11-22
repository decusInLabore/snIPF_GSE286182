# Skill module format (ClawBio skill-builder conventions, project 632)

Source: https://github.com/ClawBio/ClawBio/tree/main/skills/skill-builder (templates/SKILL-TEMPLATE.md, CONTRIBUTING.md);
Anthropic skill-authoring guidance as second priority (third-person description saying what and when; concise body;
details in referenced files). Checked by `clawbio_skill_check.py`.

## Rules
- Reformat only. Do NOT change content: every non-empty line of the previous SKILL.md body stays (verbatim; a heading
  may be demoted one level, e.g. `## 3. Outputs` -> `### 3. Outputs`). Do not rename the skill, do not change `name` or
  `description`. No new rules, parameters, thresholds or claims.
- New text only where ClawBio requires a section that has no existing counterpart; derive it strictly from what the
  module already says (description, rules, file list, existing scripts). Keep it short and professional.
- No emoji anywhere. Plain, professional language.
- Author: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Front matter (YAML, block style; never flow sequences like [])
```yaml
---
name: <unchanged>
description: "<unchanged, double-quoted>"
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: <single-cell transcriptomics | reporting | computing environment | ...>
  tags:
    - tag1
  dependencies:
    python: ">=3.10"            # if applicable
    packages:
      - package               # from the module's own dependency statements
  openclaw:
    requires:
      bins:
        - python3             # or bash / Rscript / quarto as used
    always: false
    os:
      - linux
    trigger_keywords:
      - phrase that routes here
---
```

## Body: section order (all `##`, exactly these titles)
1. `# <Skill title>` followed by one role sentence: "You are **<name>**, a project skill module for ... Your role is to ...".
2. `## Trigger` - "Fire this skill when the user says any of:" list, and "Do NOT fire when:" list (route to sibling modules).
3. `## Why This Exists` - Without it / With it.
4. `## Core Capabilities` - numbered list.
5. `## Scope` - one task; what is out of scope (sibling modules).
6. `## Input Formats` - table (Format | Extension | Required Fields | Example); existing input-contract sections go here.
7. `## Workflow` - existing workflow / ask-first / rules sections (as `###` subsections, verbatim).
8. `## CLI Reference` - existing script/command usage; "No command-line interface" if none.
9. `## Demo` - existing smoke test / worked example / examples folder; say what it shows.
10. `## Algorithm / Methodology` - existing method/rule sections.
11. `## Example Queries` - 3-6 quoted example requests.
12. `## Example Output` - short excerpt of a real output/template from the module (fenced block).
13. `## Output Structure` - existing outputs sections / file tree.
14. `## Dependencies` - Required / Optional.
15. `## Gotchas` - existing pitfalls sections (verbatim); add "You will want to... Do not..." items only if derived from existing text.
16. `## Safety` - existing checklists and safety rules (data stays local, confirmations, no destructive actions).
17. `## Agent Boundary` - what the agent decides vs what the scripts execute.
18. `## Integration with Bio Orchestrator` - trigger conditions + chaining partners (sibling modules).
19. `## Maintenance` - review cadence, staleness signals, and "Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute."
20. `## Citations` - links already referenced in the module (tools, papers, guides).
Every existing section must land in one of these; nothing is dropped.
