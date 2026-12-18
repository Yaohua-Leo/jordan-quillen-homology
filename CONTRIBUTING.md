# Contributing a mathematical result · 如何参与研究

[Open problems](OPEN-PROBLEMS.md) · [Prompts](prompts/README.md) · [Result template](contributions/TEMPLATE.md) · [Verification](REPRODUCE.md)

A small, verifiable step is welcome. A partial result could be a new three-row vanishing range, an obstruction to a lifting argument, or a trace calculation for one family of quadrics. For a correction, give the paper code, exact statement, hypotheses and the first line that fails.

## Choose the scope

1. Read the problem and the current discussion. Several methods can be pursued independently. Say which earlier statements you use and what your argument adds.
2. Record the base commit of your checkout and distinguish the paper edition from the long manuscript. Match the field, grading, rank, coefficients and representation type before comparing statements.
3. State one checkable claim. Cover an edge case and try to disprove the critical implication. A negative result about one method can be useful without deciding the original question.
4. Separate mathematical proof, bounded computations and conjectures. Explain any lifting from a finite field. A nonzero mod-$p$ minor bounds rational rank from below under the stated lattice hypotheses. A modular cycle can disappear in characteristic zero.

## Prepare a local contribution

From a clone, create a folder and a draft for one problem. Choose a short lowercase slug.

~~~sh
python -B tools/contribute.py Q4 first-pencil
~~~

This copies [the template](contributions/TEMPLATE.md) to `contributions/Q4/first-pencil/README.md` and fills in the issue and base commit. It does not stage, commit or publish. A manual copy works too. Keep any new source, data and instructions together in that folder. The Q4 worked example already computes the matrix kernel. A submission should address a further step.

For a computational contribution include the exact command, run time or memory requirements when substantial, a description of the bases and signs, and a check of the conclusion which can be run without the discovery process. For a manuscript correction include an English replacement statement or proof.

## Share only after review

You can keep a local patch, discuss a result on the relevant issue or open a draft pull request from your own fork. Use an informative title such as `[Q1] Vanishing in a specified rank-three weight`. Include `Refs #1` for Q1 and similarly for Q2–Q5. Keep the problem open during review.

If an agent helps, inspect the diff yourself before granting it any permission to publish. Summarize the contribution of people and tools and the checks you actually ran. Omit private correspondence, credentials, raw sessions and material you cannot redistribute. Do not change the released papers or their certificates for a new problem submission. The edition inventory covers the distributed files. Additional contribution folders can be reviewed independently.

The maintainer can compare the proof with the linked version, replay the finite part, and request a revision. A draft submission or a successful script run does not certify the mathematical claim.

## 中文说明

从[问题清单](OPEN-PROBLEMS.md)或[中英双语提示词](prompts/README.md)选择一题。先确认所用论文、定理编号、域、分次和生成元数，再写出本次推进的具体命题。新引理、严格反例、有限范围计算和对某条证明路线的否定都可以独立提交。

把英文结果放在 `contributions/Qn/短名称/` 内。可以只保留本地补丁。若选择公开，再从自己的 fork 提交草稿 PR，注明对应 Issue、证明位置、已复核范围、尚未解决的部分和 AI 参与情况。请先检查公开内容，不要上传私人通信、对话记录和无权转发的材料。
