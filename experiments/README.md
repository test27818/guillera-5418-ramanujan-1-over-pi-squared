# 低次数曲线族的探索记录

**Exploratory work · 探索记录**  
The main proof uses the fifteen-line construction in [§9 of the manuscript](../output/pdf/Guillera-5418.pdf). This directory also preserves earlier, more restrictive searches. Their negative results apply only to the families described. Only [certificate.py](../certificate.py) and [verify.py](../verify.py) are required to reproduce the calculations in the manuscript.

| Topic | Files | Scope |
|---|---|---|
| Icosahedral reflection lines | [Search](h3.py) · [Exact test](../certificate.py) | The search suggests candidates. The exact test verifies the chosen identity. |
| Curves and plane arrangements | [Second pass](second-pass.md) · [Other restrictions](other-restrictions.md) | Earlier models, with separate exact and finite-field tests |
| Elliptic fibrations | [Projection](../elliptic-projection.md) · [Linear](../linear-bisections.md) · [Quadratic](../quadratic-bisections.md) · [Genus two](../genus-two.md) | Supplementary notes in Chinese |

The exploratory programs use NumPy, SymPy, python-flint, C++17 with OpenMP and Singular in different combinations. Run the search scripts from this directory. The exception is the optional Jacobian comparison, run as `python experiments/norm_check.py` from the repository root. To regenerate the enumerated inputs, use `python search.py --generate` and `python six_units.py --generate` for patterns6.dat and planes5.dat. Compile lines6.cpp and redirect its standard output to candidates6.dat. Then run local6.py to produce local6.dat. Scratch files and generated solver inputs are omitted.

正文使用第 9 节的十五条直线构造。这里也保留了早期未命中的方案。各项排除只针对文中明确列出的模型，复核主文无需运行这些搜索。

[第二轮的平面参数化、双换位直线与等变构造](second-pass.md) 另列了精确排除的范围与有限域筛选的局限。

这是寻找代数曲面的一个受限方案。主文的算术判据与区间界都不依赖这些搜索。

在六次簇的稠密环面上取 $x_i=X_i^6/(6\psi M)$，其中 $M=\prod X_i$。则 $\sum x_i=1,\ \prod x_i=t=z_*/6^6$。把最后两个数合并为 $b=x_5+x_6$，令 $\lambda=x_1x_2x_3x_4 b^2$。分开它们需要开方

```math
 x_{5,6}=\frac b2(1\pm\sqrt{1-4t/\lambda}),\qquad
 (4t)^{-1}=-5971968000 .
```

一种办法是先在 $\lambda$ 变化时寻找有理曲线族，使此根号在曲线族的参数域中分裂。

程序只考虑五个函数都形如 $c_i B_i/D$，$D$ 是次数 $m$ 的无重根二元齐次式，$B_i$ 的因子都取自 $D$。每行指数和为 $m$，每列按 $(1,1,1,1,2)$ 加权和为 6。只取每列至少两个零、各行不同且没有全 1 行的情形。三个根归一化为 $0,1,\infty$。解线性关系 $\sum c_i B_i=D$ 后，对 $\lambda=c_1c_2c_3c_4c_5^2$ 作筛选。

* 运行 **search.py** 可检验三、四次模式。共得到 3 和 69 个模式。有非零系数且 $\lambda$ 变化的分别有 3 和 58 个。对这些有理参数做平方自由分解，没有命中。代码也保留了同族另外两个特殊值作比较。
* 运行 **degree5.py** 可检验五次模式。另两个根为 $x,y$，故先分解六个五次形式的系数行列式。在一个因子 $h(x,y)=0$ 上，若 $\lambda=f/g$，就检验 $f(-5971968000 f-g)$ 的范数。若它在复函数域中为平方，范数在有理函数域中应为常数乘平方，故任意两个良好有理特化的非零范数相乘应为有理平方。程序通过结式计算这一必要条件，并用 $x\mapsto x+3y$ 更换投影复核。
* 这次共得到 816 个五次模式，有 838 个因子进入范数筛选。第一次筛选剩 7 个，改变投影后仅剩 $x-2y+1=0$，其 $\lambda$ 为常数。13 个行列式恒零的模式、6 个进一步降秩的因子均未处理。单个有理不可约因子在复数域分裂时，范数筛选针对整个共轭轨道。

运行环境使用 Python 3.11、python-flint 0.9.0、SymPy 1.14。既没有覆盖所有本原曲线，也没有排除高次数、重根分母或其他构造。即使通过平方筛选，也还要证明所构造的曲面对指定周期有非零贡献。

