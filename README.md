# Guillera-5418 · A Ramanujan-type series for 1/π²

**[English](#english) · [中文](#中文)**　|　[Manuscript / 证明稿 (PDF)](output/pdf/Guillera-5418.pdf) · [Source / 源码](Guillera-5418.tex) · [Download / 下载复核包](Guillera-5418-proof.zip)

**Proposed computer-assisted proof · 计算辅助证明草稿**  
This AI-assisted manuscript is open for independent review. It has not been peer-reviewed.  
本稿由 AI 辅助完成，尚未经独立同行评审，欢迎复核。

$$
\sum_{n=0}^{\infty}
\frac{(6n)!}{(n!)^6}
\frac{(-1)^n(5418n^2+693n+29)}{6^{6n}80^{3n}}
=\frac{128\sqrt{5}}{\pi^2}.
$$

## English

This repository studies **Jesús Guillera’s 2003 conjecture, equation (2–4)**, also listed as **DPVZ Table 2.10, entry 13**. Its identifiers are **5418n^2 + 693n + 29**, **z = −1/512000 = −1/80³**, and **128√5/π²**. The full manuscript is in Chinese. The overview and reproduction instructions are in both English and Chinese.

The associated generalized hypergeometric function is a **5F4**. With $\theta=z\frac{d}{dz}$, write

$$
F(z)={}_5F_4\left(\begin{matrix}
1/6,\ 1/3,\ 1/2,\ 2/3,\ 5/6\\
1,\ 1,\ 1,\ 1
\end{matrix}\middle|z\right).
$$

The proposed evaluation is $(5418\theta^2+693\theta+29)F(-1/512000)=128\sqrt{5}/\pi^2$. The related $1/\pi$ series at the same argument uses the linear polynomial $5418n+263$.

### What to check first

1. **Start at §9, equation (19)** of the [13-page manuscript](output/pdf/Guillera-5418.pdf). Fifteen reflection lines of the icosahedron give six quintic forms. Their signed sum of cubes produces the factor $24\sqrt5$ and a surface of degree at most 36 on the Dwork sextic fourfold at $\psi^2=-80$.
2. **Check the nonzero residue in §§9.2–9.3.** A calculation over the field of 101 elements gives ranks 361, 369 and 370. The Koszul argument supplies the upper bound in characteristic zero that makes the rank increase conclusive.
3. **Check the passage to exact periods in §§5–8.** Integer intersection numbers and a denominator bound turn rigorous intervals into equalities. Sections 2–4 derive the normalization from a residue identity. Numerical agreement alone would leave this step open.

### Reproduce the calculations

Run these commands from the repository root with Python 3.11 and assertions enabled. The two scripts are independent. [verify.py](verify.py) uses only the standard library.

~~~sh
python -m pip install -r requirements.txt
python certificate.py
python verify.py
~~~

[certificate.py](certificate.py) checks the polynomial identity, the incidence pattern and the finite-field ranks. Expect 15 double points, 10 triple points, 6 fivefold points and ranks **361, 369, 370**. The interval check reports an absolute error below $10^{-600}$ for the series and for each of the two candidate period ratios, 60 and 80. These scripts check the finite calculations. The geometric and analytic arguments are in the manuscript.

To repeat the rank calculation at two additional primes, run the following Python code.

~~~python
from certificate import arrangement, certificate
points = arrangement()
certificate(points, 109, 11)
certificate(points, 191, 89)
~~~

### Related work and review

The [search notes](experiments/README.md) record earlier constructions and their limits. The exploratory programs are separate from the two verification scripts. To report a gap or a discrepancy, please [open an issue](https://github.com/test27818/guillera-5418-ramanujan-1-over-pi-squared/issues) with the section or equation number, the commit, and any reproducible output.

## 中文

本仓库研究 **Guillera 于 2003 年提出的拉马努金型 $1/\pi^2$ 级数猜想**，对应原文式（2–4）和 DPVZ 表 2.10 第 13 项。检索时也可用 **5418n² + 693n + 29**、**−1/512000**、**128√5/π²** 或 **Guillera-5418**。同一参数处另有含 $5418n+263$ 的 $1/\pi$ 公式，两题的超几何系数不同。

### 证明思路与复核重点

1. **先看[中文证明稿](output/pdf/Guillera-5418.pdf)第 9 节式（19）。** 正二十面体的 15 条反射线给出六个五次式。它们的带符号立方和产生 $24\sqrt5$，从而在 $\psi^2=-80$ 的 Dwork 六次四维簇上构造出次数至多 36 的代数曲面。
2. **第 9.2–9.3 节检验留数非零。** 模 101 的三项秩为 361、369、370。Koszul 正合列给出特征零下的维数上界，保证最后一次秩增加足以推出非零性。
3. **第 5–8 节把区间界转化为精确等式。** 关键是整数交数和代数周期的分母界。第 2–4 节再由留数恒等式推出右端常数。程序复核有限计算，解析延拓、上同调和迹的论证仍需逐步审阅。

### 复现方法

在仓库根目录运行下列命令。建议使用 Python 3.11，并保留断言检查。

~~~sh
python -m pip install -r requirements.txt
python certificate.py
python verify.py
~~~

[代数验证程序](certificate.py) 应报告 15 个二重点、10 个三重点、6 个五重点，以及矩阵秩 **361、369、370**。可按英文部分的代码在模 109 和模 191 下复算。[区间验证程序](verify.py) 只依赖 Python 标准库，检查级数及两个周期比的误差界均小于 $10^{-600}$。单独下载复核包时，依赖安装命令见证明稿末页。

[探索记录](experiments/README.md) 列出了已尝试的构造、排除范围和局限，方便其他研究者接续工作。发现问题时欢迎在 [Issues](https://github.com/test27818/guillera-5418-ramanujan-1-over-pi-squared/issues) 标明章节、公式编号和对应的提交版本。

## Files · 文件

| File | Contents | 内容 |
|---|---|---|
| [PDF](output/pdf/Guillera-5418.pdf) · [Markdown](Guillera-5418.md) · [LaTeX](Guillera-5418.tex) | Full Chinese manuscript in three formats | 中文证明稿及源文件 |
| [Proof bundle](Guillera-5418-proof.zip) | Original PDF, Markdown, LaTeX and both verification scripts | 原始证明稿与两份验证脚本 |
| [Algebra](certificate.py) · [Intervals](verify.py) | Exact algebra and rigorous interval tests | 精确代数与严格区间验证 |
| [Exploratory notes](experiments/second-pass.md) · [Elliptic projection](elliptic-projection.md) | Earlier searches and geometric restrictions | 早期搜索和几何限制 |

## Search terms · 检索词

**Guillera's 1/pi^2 conjecture** · Ramanujan–Guillera series · 5418n^2+693n+29 · (-1)^n/80^(3n) · 128 sqrt(5)/pi^2 · Dwork sextic fourfold · algebraic cycles · Picard–Fuchs equation · icosahedral symmetry

**Guillera 猜想** · 拉马努金型级数 · 圆周率平方倒数 · 广义超几何函数 · Dwork 六次四维簇 · 代数循环 · 计算机辅助证明

## References · 题目出处

- Jesús Guillera, [About a New Kind of Ramanujan-Type Series](https://www.plouffe.fr/simon/Citations/About%20a%20New%20Kind%20of%20Ramanujan-Type%20Series.pdf#page=3), equation (2–4), 2003.
- Lassina Dembélé, Alexei Panchishkin, John Voight and Wadim Zudilin, [Special Hypergeometric Motives and Their L-Functions: Asai Recognition](https://jvoight.github.io/articles/hgm-asai-061920.pdf#page=5), Table 2.10, row 13.
- Henri Cohen and Jesús Guillera, [Rational Hypergeometric Ramanujan Identities for 1/πᶜ](https://arxiv.org/abs/2101.12592), for background on shifted series.
