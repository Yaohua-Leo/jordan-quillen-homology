# Jordan 代数与 Quillen 同调

**Jordan algebras and Quillen homology**

[English overview](README.en.md) · [6 页英文导读](reader/Reading-guide.pdf) · [9 篇论文及 TeX](papers/README.md) · [下载 221 页合订本](https://raw.githubusercontent.com/Yaohua-Leo/jordan-quillen-homology/main/reader/Jordan-homology-2026-12-18.pdf) · [下载 931 页长稿](https://raw.githubusercontent.com/Yaohua-Leo/jordan-quillen-homology/main/monograph/Jordan-Quillen-Indexed.pdf)

一个自由 Jordan 代数的高阶 Quillen 同调消失。把它送到对应的 Tits–Allison–Gao Lie 代数后，普通 Lie 同调却能留下非零类。**这些类最早在哪里出现？哪个上同调乘积能检测它们？它们能否沿中心扩张提升？**

[主论文 A01](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf) 在特征零下研究这些问题。如果先看一个结论，推荐读 **第 68 页的比较表**。如果想从定义开始，先看 [N02 的平方零例子](notes/Jordan-DRep-Notes.pdf#page=18)。这里的论文均为研究稿。

## 按问题阅读

| 问题 | 从哪里开始 | 定位 |
| --- | --- | --- |
| 元数 13 的首个伴随三阶障碍有多大？哪些分量是本原的？ | [A01 · 首次出现](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=2) | 定理 1.1、21.1，[证明](papers/PROOFS.md#a01) |
| Dotsenko–Hentzel 计算中相差的两个维度来自哪里？ | [A01 · 二生成元反例](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=24) | 第 9–11 节，定理 1.3–1.5 |
| Lie 同调、Tor、Ext 和 dg Koszul 对偶如何衔接？ | [A01 · 公式索引](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=6) | [式 (1.6)–(1.9)](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L300-L328) 和 [式 (12.5)–(12.14)](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L2906-L3034) |
| 为什么两个中间余乘积都消失的类有不同的提升行为？ | [A01 · 中心扩张](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.pdf#page=55) | 定理 19.1、20.1，命题 20.2 |
| 增加生成元或作幂零截断后会怎样？ | [B01 · 增长](papers/B/01-Generators-and-Growth.pdf) 和 [B03 · 幂零阈值](papers/B/03-Nilpotence-and-Two-Types.pdf) | 两文的定理 1.1–1.2 |
| 标量表示与导出自同态为什么表现不同？ | [B06 · 导出标量表示](papers/B/06-Scalar-Representations.pdf) | 定理 1.1、1.2 和三重 Massey 乘积 |
| 矩阵迹看不到的类能由 Albert 代数检测吗？ | [C01 · 导出迹](papers/C/Jordan-Derived-Traces.pdf#page=29) | 第 11、13、14、16 节，[计算证书](checks/C01/README.md) |

## 从元数 13 到权重 19

设 $W=L(2)$ 是外部 $\mathfrak{sl}_2$ 的伴随表示，$A_j(V)$ 是它在自由 Jordan 代数对应的普通 Lie 同调 $H_j$ 中的重数空间。$a_j(n)$ 表示多重线性部分。元数 $n$、输入权重和同调次数 $j$ 分开计数。

$$
a_3(13)=[6,6,1]\oplus[6,5,1,1]\oplus[6,4,3]\oplus[5,4,4].
$$

- 四个 Specht 分量的维数之和为 **16,016**。取三个生成元后有 39 个伴随拷贝，其中 3 个来自唯一本原分量 $[5,4,4]$。取两个生成元后，四个分量全部消失。
- 在二生成元平面上，首个投影障碍出现在权重 19，位于第四同调。其伴随重数空间是 $(\det V)^9\otimes V$，维数为 2。这解释了 [Dotsenko 和 Hentzel](https://arxiv.org/abs/2507.00437) 的维数差 $262656-262658=-2$。
- 该类的中间余乘积为零，两个外余乘积均非零。检测它的三次因子具有外部类型 $L(4)$。因此要在完整 Ext 代数中相乘后再投影，见 [式 (12.14)](papers/A/Jordan-Obstructions-and-Yoneda-Products-Koszul.tex#L3023-L3037)。
- **二生成元结论保留了秩的限制。** 当生成元多于两个时，第四伴随同调的首次权重仍是本文集的开放问题。

## 和你的 agent 一起研究

[复制中英文提示词](prompts/README.md) · [精确假设与已知范围](OPEN-PROBLEMS.md) · [研究讨论](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues)

| 问题 | 一个具体起点 | 讨论 |
| --- | --- | --- |
| [Q1 · 三个生成元上的首次权重](prompts/Q1.md) | 检查权重 19 以前恰有三行的 Schur 分量 | [#1](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/1) |
| [Q2 · 两步中心提升](prompts/Q2.md) | 检验第四层过滤条件能否保证第二次提升 | [#2](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/2) |
| [Q3 · 代入下的有限生成性](prompts/Q3.md) | 在元数 14 中除去所有来自低元数的代入 | [#3](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/3) |
| [Q4 · 二次关系与迹检测](prompts/Q4.md) | 对[已算出的二维矩阵迹核](checks/Q4/README.md)检验 Albert 迹 | [#4](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/4) |
| [Q5 · 七字母类的最小检测靶](prompts/Q5.md) | 寻找更小的非半单靶，或证明维数下界 | [#5](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues/5) |

每份提示词都给出原文位置和复核方法，默认只在本地生成结果。一个有证明的特例、反例或方法障碍都可以单独提交。分享前请先阅读[贡献指南](CONTRIBUTING.md)和[提交模板](contributions/TEMPLATE.md)。

## 资料、验证和引用

- [分篇目录](papers/README.md)与[证明索引](papers/PROOFS.md)把 63 个研究结果、21 个公式和 16 个讲义主题链接到 TeX 原文。合订本保留每篇论文自己的页码和定理编号。
- [长稿导览](monograph/README.md)提供 931 页原稿、[1,123 条陈述索引](monograph/Statement-Index.csv)、[章节目次](monograph/CONTENTS.md)和版本说明。另有 [2 份讲义](notes/README.md)与 [9 份补充稿](supplements/README.md)。早期稿中的部分问题已在后文解决。
- [复现说明](REPRODUCE.md)区分文件校验、证书检验和完整矩阵复算。[计算目录](checks/README.md)列出各篇的入口。快速体验可以在仓库根目录运行以下命令，只需 Python 标准库。

~~~sh
python -B -X utf8 tools/verify.py
python -B -X utf8 tools/examples.py
python -B -X utf8 checks/Q4/pencil.py
~~~

本版整理于 **2026 年 12 月 18 日**。研究工作使用了 AI 辅助推导、撰写、计算与审读，尚未经期刊同行评审，也未作完整的形式化验证。引用时请注明单篇题名、所用版本、定理编号和 Git 提交号。欢迎通过 [Issues](https://github.com/Yaohua-Leo/jordan-quillen-homology/issues) 报告错误。
