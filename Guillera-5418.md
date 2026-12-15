# 用十五条直线证明 Guillera 的 5418 级数

**摘要**　本文证明 Guillera 于 2003 年提出的含二次式 $5418n^2+693n+29$ 的级数恒等式。构造的核心是 15 条直线与 6 个五次式，它们在 Dwork 六次四维簇上给出一张次数至多 36 的代数曲面。我们用模 101 的矩阵秩和特征零的 Koszul 正合列证明该曲面的留数非零，再利用整数交数、代数周期的分母界和严格区间运算确定周期关系。最后由一个逐项留数恒等式求出归一化常数。

**阅读顺序**　想先看构造，可从第 9 节式 (19) 开始。第 2 至 4 节把级数求值化为一个指定周期的四个等式。第 5 至 8 节证明精确判据，第 9 节给出满足判据的曲面。复核仅需文末列出的两个脚本。

## 1　题目

按 [Guillera 原文式 (2–4)](https://www.plouffe.fr/simon/Citations/About%20a%20New%20Kind%20of%20Ramanujan-Type%20Series.pdf#page=3)，设


```math
 P(t)=At^2+Bt+C=5418t^2+693t+29,\qquad z_*=-1/512000,
 \qquad \theta=z\,d/dz .
```


```math
 F(z)=\sum_{n\ge0}\frac{\prod_{j=1}^5(j/6)_n}{(n!)^5}z^n
     =\sum_{n\ge0}\frac{(6n)!}{(n!)^6}\left(\frac{z}{6^6}\right)^n.
```


要证明的是

```math
 S=(P(\theta)F)(z_*)\ =\ \frac{128\sqrt5}{\pi^2}.
 \tag{1}
```

第二个展开由把 $1,\ldots,6n$ 按模 6 分组得到。系数的相邻比小于 1，且 $P(n+1)/P(n)\le P(1)/P(0)<212$，故交错级数给出 $S>0$。同一参数处还有带 $5418n+263$ 的三阶公式，两者的级数系数不同。

[DPVZ 表 2.10](https://jvoight.github.io/articles/hgm-asai-061920.pdf#page=5) 把本题列为第 13 项。[Yang 和 Zhang 的预印本](https://hexagonmath.org/pdf/2611.00880v1) 处理的是第 15 项，参数为 $7^{-4}$。

## 2　一个可逐项证明的恒等式

对任意二次多项式 $P$，记

```math
 U(x,z)=\sum_{n\ge0}P(n+x)z^n
 \frac{\prod_{j=1}^5(x+j/6)_n}{(1+x)_n^5}.
```

以下等式对 $|z|<1$ 成立。

```math
 \boxed{\quad [x^4]\,U(x,z)U(-x,z)=\frac{A^2}{1-z}.\quad}
 \tag{2}
```


**证明**　固定 $N\ge0$，引入有理函数

```math
 R_N(s)=P(s)P(N-s)
 \frac{\displaystyle\prod_{m=0}^{N-1}\prod_{j=1}^5(s-m-j/6)}
 {\displaystyle\prod_{m=0}^{N}(s-m)^5}.
```

在 $s=k+x$，把分子以 $m=k$ 为界分成两段。利用 $j\mapsto6-j$ 的对称性，得到

```math
 x^5 R_N(k+x)=P(k+x)P(N-k-x)
 \frac{\prod_j(x+j/6)_k\,(-x+j/6)_{N-k}}
 {(1+x)_k^5(1-x)_{N-k}^5}.
```

因此 $[z^Nx^4]U(x,z)U(-x,z)$ 等于 $R_N$ 在 $0,\ldots,N$ 处的留数之和。无穷远展开为 $A^2/s+O(s^{-2})$，留数定理给出此和恰为 $A^2$。对 $N$ 求和即得 (2)。在 $|x|\le1/12$ 上，每个单步因子 $(n+x+j/6)/(n+x+1)$ 的绝对值至多为 1，保证了所需的局部一致收敛。证毕。

### 常数从哪里来

使用实对数，令

```math
 V(x)=\frac{\Gamma(1+6x)}{\Gamma(1+x)^6}
       \left(\frac{|z_*|}{6^6}\right)^x U(x,z_*).
```

令 $v_i=[x^i]V(x)$，则 $v_0=S$。反射公式给出

```math
 \frac{6\pi x}{\sin6\pi x}
 \left(\frac{\sin\pi x}{\pi x}\right)^6
 =1+5\pi^2x^2+\frac{59}{3}\pi^4x^4+O(x^6).
```

故 (2) 可以写为

```math
 [x^4]\left(1-5\pi^2x^2+\frac{16}{3}\pi^4x^4\right)V(x)V(-x)
 =\frac{5418^2}{1-z_*}. \tag{3}
```

一个足够的特殊值关系为

```math
 \frac{V(x)}{V(0)}
 =1-\frac{15}{2}\pi^2x^2+\frac{887}{8}\pi^4x^4+O(x^5).
 \tag{4}
```

式 (4) 只涉及各阶系数的比例。下文将证明它。代入后，式 (3) 左端就是

```math
 S^2\pi^4\left(2\frac{887}{8}+\frac{225}{4}+75+\frac{16}{3}\right)
 =\frac{1075}{3}\pi^4 S^2 .
```

由

```math
 \frac{3\cdot5418^2}{1075(1-z_*)}=81920=5\cdot128^2
```

及 $S>0$ 得 (1)。关于移位级数的背景可参见 [Cohen–Guillera 的综述](https://arxiv.org/abs/2101.12592)。这里不用假设任何双边级数的收敛性。

## 3　把式 (4) 改写为整周期问题

令 $Q(t)=\prod_{j=1}^5(t+j/6)=\sum_{j=0}^5 q_jt^j$，
$L=\theta^5-zQ(\theta)$。在正实轴取实对数，再从上半平面到达 $z_*$。定义

```math
 Y(x,z)=\sum_{n\ge0}\frac{\Gamma(1+6(n+x))}{\Gamma(1+n+x)^6}
                   \left(\frac{z}{6^6}\right)^{n+x},
 \qquad y_j(z)=[x^j]Y(x,z).
```

由递推 $LY=x^5\Gamma(1+6x)(z/6^6)^x/\Gamma(1+x)^6$，故 $y_0=F,\ldots,y_4$ 是 $L$ 的五个解，在零点的对数次数分别是 $0,\ldots,4$。

记 $M_0,M_1$ 为从 $0<z<1$ 出发分别逆时针绕 0、1 一圈的解析延拓。定义

```math
 D_k=M_0^k(1-M_1)F,\qquad
 \mathbf f=(F,D_{-2},D_{-1},D_0,D_1)^t .
```

为避免用绕圈数值积分，下面直接计算这些解。对四阶截断的幂级数定义

```math
 \lambda(g)=2g_0-\frac{15}{8\pi^2}g_2+\frac{3}{8\pi^4}g_4,
 \qquad g_j=[x^j]g .
```

则

```math
 D_k=\lambda\!\left(e^{2\pi ikx}Y(x,z)\right). \tag{5}
```


### 式 (5) 的证明

有 $Q(-1-t)=-Q(t)$。对任意两解定义

```math
 \mathcal B(h,y)=\sum_{i=0}^4(-1)^i(\theta^i h)\theta^{4-i}y
 -\sum_{j=1}^5q_j\sum_{i=0}^{j-1}(-1)^i
       \theta^i(zh)\,\theta^{j-1-i}y .
 \tag{6}
```

逐项微分可得 $\theta\mathcal B=hLy+yLh=0$。把 $z$ 趋于 $0^+$，用
$(x+s)\sum_{i=0}^4(-x)^is^{4-i}=x^5+s^5$，可在模 $(x^5,s^5)$ 的乘积里把乘在该和式上的 $s$ 换成 $-x$。所有带正次幂 $z$ 的项乘上任意固定次对数后仍趋零。于是

```math
 \mathcal B(y_i,y_j)=(-1)^j[x^{i+j-4}]
 \frac{6\pi x}{\sin 6\pi x}\left(\frac{\sin\pi x}{\pi x}\right)^6 ,
```

负指标按零算。矩阵对称且非退化。代入可见
$\mathcal B(\lambda(Y),y_j)=c\,\delta_{0j}$，其中 $c=3/(8\pi^4)$。

在 $z=1$ 的指标为 $0,1,2,3,3/2$。直接代入泰勒级数时前四个系数自由，往后递推的主因子为 $m(m-1)(m-2)(m-3)(m-3/2)$，对 $m\ge4$ 非零。剩下一个解是 $(1-z)^{3/2}$ 乘以首项非零的解析函数。由 Stirling 展开，去掉 $z^{n+x}$ 后的系数为

```math
 \frac{\sqrt6}{(2\pi)^{5/2}} n^{-5/2}(1+O(n^{-1}))
```

且对小复数 $x$ 一致。主项不含 $x$，故 $y_1,\ldots,y_4$ 在 $z\to1^-$ 时二阶导数有界。具体地，余项对 $x$ 的固定阶系数是 $O(n^{-7/2})$，主项贡献含有 $(\log z)^j$，足以消去二阶导数的平方根发散。因而它们恰好张成 $M_1$ 的不动空间。

单值变换保持 $\mathcal B$，故 $\lambda(Y)$ 张成 $-1$ 特征线。它在 $y_0$ 方向的系数为 2，所以 $(1-M_1)F=\lambda(Y)$。再用 $M_0Y=e^{2\pi ix}Y$ 得 (5)。

### 两个比值

定义 $p_k=(P(\theta)D_k)(z_*)$。由 (5)，

```math
 p_k=\lambda(e^{(2k+1)\pi ix}V(x)),\qquad p_{-k-1}=\overline{p_k}.
```

于是式 (4) 等价于

```math
 \boxed{p_0/S=60,\qquad p_1/S=80.} \tag{7}
```

确实，虚部分别给出 $v_1,v_3$ 的两个独立齐次方程，实部给出 $v_2,v_4$ 的两个独立方程。反过来，将 (4) 代入得到

```math
 p_k/S=\frac{(2k+1)^4+150(2k+1)^2+3689}{64}.
```

任意整数 $k$ 下右侧都是整数。

## 4　把两个周期比转成一个指定解的四个等式

在基 $\mathbf f$ 中，$\mathcal B$ 的矩阵为 $cG$。这是由 (5) 以及
$\lambda(e^{2\pi imx})=(m^4+15m^2+8)/4$ 直接得到的，其中

```math
 G=\begin{pmatrix}
 0&1&1&1&1\\
 1&2&6&21&56\\
 1&6&2&6&21\\
 1&21&6&2&6\\
 1&56&21&6&2
 \end{pmatrix},\quad \det G=216.
```

定义

```math
 b=(315,7,-3,-3,7)^t,\qquad w=(1,80,60,60,80)^t,
 \qquad H=b^t\mathbf f .
```

有 $Gb=8w$，$b^tGb=8600$。令 $H_i=(\theta^i H)(z_*)$。式 (7) 等价于

```math
 \boxed{H_0=H_1=0,\qquad
 H_3=-\frac{1523}{11907}H_2,\qquad
 H_4=\frac{1011571}{189035532}H_2.} \tag{8}
```

证明如下。式 (7) 正好要求两个线性泛函 $\mathcal B(H,-)$ 和 $y\mapsto(P(\theta)y)(z_*)$ 成比例。在常点 $z_*$ 五个初值任意，比较 $\theta^4y,\theta^3y$ 的系数先得 $H_0=H_1=0$。此时 (6) 中其余三个系数从高到低为

```math
 (1-z_*)H_2,\quad -(1-z_*)H_3+\tfrac12z_*H_2,\quad
 (1-z_*)H_4-\tfrac32 z_*H_3-\tfrac{31}{36}z_*H_2.
```

与 $(5418,693,29)$ 成比例就给出 (8)。反向推理也成立，因为 $H$ 非零，五个初值不能全为零。

特别地，仅证明 $H$ 在 $z_*$ 有二重零点还缺少后两个条件。

## 5　严格区间与整数向量的唯一性

同目录的 [verify.py](verify.py) 只用 Python 标准库。它给出以下严格不等式，界的推导见第 7 节。

```math
 |S-128\sqrt5/\pi^2|<10^{-600},\qquad
 |p_0/S-60|,\ |p_1/S-80|<10^{-600}.
 \tag{9}
```

从而只要能**独立证明**两个比值都是分母不超过 $10^{590}$ 的有理数，就能得到 (7)。还有一个能用在曲面搜索上的更强结论。

在 $z_*$ 取如下实矩阵，第一行是 $G$ 的第一行。

```math
 T=\begin{pmatrix}
 (0,1,1,1,1)\\
 \Re(\mathbf f^t)\\
 \Im(\mathbf f^t)\\
 \Re(\theta\mathbf f^t)\\
 \Im(\theta\mathbf f^t)
 \end{pmatrix}.
```

这里后四行各有五个元素。程序验证

```math
 |\det T|>10^{-3},\quad \max_{ij}|T_{ij}|<10^3,\quad
 \|Tb-(8,0,0,0,0)^t\|_\infty <10^{-600}.
 \tag{10}
```


**整数向量判据**　若 $a\in\mathbb Z^5$ 满足 $Ta=(m,0,0,0,0)^t$ 且 $|m|\le10^7$，则

```math
                         8a=mb.
 \tag{11}
```

由余子式界，$\|T^{-1}\|_\infty\le 5\cdot4!\cdot10^{12}\cdot10^3$。因此
$\|8a-mb\|_\infty\le |m|\|T^{-1}\|_\infty10^{-600}<1$，而该向量整，结论成立。特别地，任何这个范围内的非零解都会严格证明 $H_0=H_1=0$。这一步用到了整数性，不能单靠 (9) 推出同样的结论。

## 6　一个可用代数曲面验证的充分条件

令 $X_\psi\subset\mathbb P^5$ 为

```math
 6\psi X_1X_2X_3X_4X_5X_6=\sum_{i=1}^6 X_i^6,\qquad
 z=\psi^{-6},\quad \psi_*^2=-80 .
```

选取与第 3 节路径相符的六次根，或用乘一个六次单位根的坐标同构转到 $\psi_*=4\sqrt{-5}$。在 $X_6=1$ 上记

```math
 W=6\psi x_1\cdots x_5-1-\sum_{i=1}^5 x_i^6,\qquad
 \Omega=\operatorname{Res}_{X_\psi}\frac{6\psi\,dx_1\wedge\cdots\wedge dx_5}{W}.
```

取留数方向使下述环面周期首项为正。对闭代数曲面 $Z\subset X_{\psi_*}$，令

```math
 J_i(Z)=\int_Z \nabla_\theta^i\Omega .
```

这里使用 Gauss–Manin 联络，等价于先把同调类局部平行移动，再求周期导数。可以用代数 de Rham 上同调中的杯积计算三个 $J_i$ 的比值，共同的比较因子会约去。

**曲面判据**　若能找到一张满足下列条件的曲面，式 (1) 就成立。

* $\deg Z\le36$，且 $J_2(Z)\ne0$。
* $J_3(Z)/J_2(Z)$ 与 $J_4(Z)/J_2(Z)$ 均为有理数，约分后分母至多 $10^{160}$。

下面证明这个判据。它不预设这样的曲面存在。

### 环面与交数

在 $|\psi|>1$ 时固定 $|x_1|=\dots=|x_4|=1$。由 Rouché 定理，方程 $W=0$ 在 $|x_5|<1$ 中恰有一个单根。令 $\gamma$ 为这个根的图像。对第五个变量取留数，再对其余变量取常数项，得到

```math
 (2\pi i)^{-4}\int_\gamma\Omega
 =\operatorname{CT}_{x_1,\ldots,x_5}
 \frac{1}{1-(1+\sum_{i=1}^5x_i^6)/(6\psi x_1\cdots x_5)}
 =F(z).
```

判别根数时在 $|x_5|=1$ 上用 $6|\psi|>6$。在常数项展开中六个加数只有各取 $n$ 次才贡献常数项。注意 $z_*\ne 1,0$，所用纤维光滑。事实上若 $W$ 及其齐次梯度同时消失，各坐标必须非零，乘起六条偏导数方程便得 $\psi^6=1$。

考虑保持坐标乘积的对角六次单位根群，除去共同标量。环面类在该群下不变，且与超平面类的平方配对为零，因为它落在仿射图里。对角不变的本原中维同调维数是 5。一个检验方法是在费马纤维 $\psi=0$ 用 Griffiths 留数描述本原上同调。雅可比环中各变量指数在 $0,\ldots,4$ 之间，不变性迫使六个指数相等，故恰有五个单项式。维数沿光滑族不变。有关 Dwork 族的不变部分可参看 [Katz 的论文](https://web.math.princeton.edu/~nmk/dworkfam64.pdf) 和 [Harris 的讲义](https://webusers.imj-prg.fr/~michael.harris/SatoTate/notes/Dworkfamily.pdf)。

把 $\mathbf f$ 各分量实现为 $\gamma$ 及其上述整单值变换之差的周期，相应整同调类写为 $\gamma_i$，下标从 0 起，$\gamma_0=\gamma$。绕 0 时用坐标乘单位根的同构识别纤维，它保持归一化形式。由 $\det G\ne0$ 知这五个类线性无关，从而张成整个不变本原部分。

这些类的交矩阵是 $\kappa G$，其中 $\kappa\ne0$，无需求出它。为说明这点，先在不变本原同调上用周期映射把交配对搬到解空间。该映射已由五个独立周期给出同构。本原部分的交配对非退化，对有限群取平均是自伴投影，故不变部分也非退化。交配对与 $\mathcal B$ 都在单值作用下不变。两配对之间的线性算子与 $M_0,M_1$ 对易，故在 $M_1$ 的一维负特征空间上作用为标量。该线的 $M_0$ 轨道张成全空间，因为
$(M_0-1)^4D_0=6F$，这可由 (5) 直接验算。因此算子为标量。

令 $d_i=Z\cdot\gamma_i\in\mathbb Z$，$d=(d_i)^t$。由于 $\Omega$ 为不变本原类，$Z$ 的归一化周期为

```math
 (2\pi i)^{-4}\int_Z\Omega=\kappa^{-1}(G^{-1}d)^t\mathbf f .
 \tag{12}
```

此式在局部平行移动后继续成立。又因为 $Z$ 为代数曲面，$\Omega$ 与 $\nabla_\theta\Omega$ 的 Hodge 滤过次数至少为 3，故 $J_0(Z)=J_1(Z)=0$。

只需要界定第一个交数。把环面的四个半径稍作一般扰动，图像仍在原同调类中。由正则值定理可使与 $Z$ 的交点横截，避开低维奇异层。在仿射图中每个交点产生 $Z\times\overline Z$ 上的一个孤立解

```math
                      x_i y_i=r_i^2,\qquad 1\le i\le4 .
```

这是实横截方程的复化，在该点也满秩。仿射积的次数为 $(\deg Z)^2$，对四个二次方程使用 Bézout 界得

```math
                       |d_0|\le16(\deg Z)^2 .
 \tag{13}
```

这个计数允许其他地方存在正维分量，因为只取孤立解的上界。

### 用整数性确定周期

取 $a=216G^{-1}d\in\mathbb Z^5$。由 (12) 及 $J_0=J_1=0$，有
$Ta=(216d_0,0,0,0,0)^t$。由 (13) 得 $|216d_0|\le216\cdot16\cdot36^2<10^7$，可用 (11)，得到

```math
                     a=27d_0 b .
```

若 $d_0=0$，则 $a=0$，由 (12) 得 $J_2=0$，与假设矛盾。因此 $Z$ 的周期是 $H$ 的非零常数倍，特别是 $H_0=H_1=0$。

由程序的另两条严格界，

```math
 \left|\frac{H_3}{H_2}+\frac{1523}{11907}\right|<10^{-600},
 \qquad
 \left|\frac{H_4}{H_2}-\frac{1011571}{189035532}\right|<10^{-600}.
```

两个不同的有理数之差的绝对值至少是其分母乘积的倒数。代入曲面判据的分母上界便严格得到 (8)，进而依次得到 (7)、(4)、(1)。证毕。

### 微分形式的表达式

写 $u=6\psi x_1\cdots x_5/W$。由 $\theta=-(\psi/6)\partial_\psi$ 直接微分得到

```math
 P(\nabla_\theta)\Omega=
 \operatorname{Res}_{X_\psi}
 \frac{6\psi}{W}(301u^2-336u+64)\,dx_1\wedge\cdots\wedge dx_5 .
```

右边按高阶极点的上同调留数理解。第 9 节将直接检验曲面的留数非零，第 8 节负责控制两个比值的分母。

## 7　误差界如何复核

在本目录运行 `python verify.py`，使用普通 Python 3.9 或更新版本，保留断言。程序用整数存储以 $10^{-675}$ 为网格的区间端点，乘除法向外舍入。

1. 取前 127 项，分别计算 $P(t)$ 换为 $1,t,\ldots,t^4$ 的 $U$ 的前五个泰勒系数。在 $|x|=1/12$ 上，去掉 $z^n$ 的第 $n$ 项模长至多 $(n+1)^4$。余项的系数由 Cauchy 估计统一界为

   ```math
   2\cdot12^4(N+1)^4/512000^N,\qquad N=127.
   ```

2. 实对数归一化因子的对数至四阶为

   ```math
   -\log(6^6\cdot512000)x+\tfrac52\pi^2x^2
   -70\zeta(3)x^3+\tfrac{43}{12}\pi^4x^4 .
   ```

   用 Machin 公式和反双曲正切级数包围 $\pi$ 与对数，余项界为首个忽略幂的两倍。平方根用整数平方根包围。
3. 对 $\zeta(3)$ 用

   ```math
   \tfrac34\zeta(3)=\sum_{k\ge1}\frac{H_k^2+H_k^{(2)}}{2k\,2^k}.
   ```

   这由把 $1/(1+t)$ 展开为 $\sum_{k\ge1}(1-t)^{k-1}/2^k$，代入 $\tfrac12\int_0^1 \log^2t/(1+t)\,dt$ 并对 beta 积分求两次导数得到。第 $k$ 项至多 $k/2^k$，第 $K$ 项后的总余量至多 $(K+2)/2^K$。
4. 由 (5) 分别算实部与虚部，直接对 $T$ 做行列式展开。整个过程没有把任何近零量替换成零。

这些计算给出严格区间。以下两节将分别证明有理分母界和所需曲面的存在性。

## 8　用曲面的次数控制分母

下面把第 6 节的两个分母条件去掉。次数 36 是为第 9 节的显式曲面选取的，精度有充分余量。

**充分条件**　设 $Z\subset X_{\psi_*}$ 是定义在数域上的几何整曲面。若

```math
          \deg Z\le36,\qquad J_2(Z)\ne0,
          \tag{14}
```

则 (1) 成立。最后给出的式 (17) 能用代数运算检验非零性。

### 8.1　一个统一分母

在齐次坐标中记

```math
 M=\prod_{i=1}^6 X_i,\quad W=6\psi M-\sum X_i^6,\quad
 \Omega_0=\iota_{\sum_i X_i\partial_{X_i}}(dX_1\wedge\cdots\wedge dX_6).
```

整体方向符号按第 6 节选定。置

```math
 \Delta=6(1-\psi_*^6)=6\cdot512001,\qquad
 L_0=6^4\,11!\,\Delta^9<10^{70},\qquad
 K_i(Z)=J_i(Z)/(2\pi i)^2 .
```

要用的算术事实为

```math
       L_0 K_i(Z)\in\overline{\mathbb Z},\qquad i=2,3,4,
       \tag{15}
```

其中 $\overline{\mathbb Z}$ 表示代数整数。下面给出推导，特别处理可能有坏约化的素数。由留数与 Gauss–Manin 微分相容，$J_i$ 可在 $Z$ 上方的小圆管积分计算，圆管积分后除以 $2\pi i$。使用的有理 5 形式为

```math
 \eta_i=\left(-\frac{\psi}{6}\partial_\psi\right)^i
           \frac{6\psi\Omega_0}{W}
       =\frac{N_i\Omega_0}{W^{i+1}} .
```

在 $\psi_*$ 处，$6^4N_i$ 有代数整数系数。这里取的是原有理形式的参数导数，圆管本身移动造成的项积分为零。这也是 [Griffiths 的有理积分留数方法](https://www.cimat.mx/~luis/seminarios/Teoria-de-Hodge/period_integral_I.pdf) 的直接应用。

**构造法向量。** 在整数系数环中模去 $X_i^5-\psi M/X_i$ 后，$X_i^6=\psi M$，而将六个五次关系相乘得 $M^5=\psi^6 M^5$。从而 $\Delta X_i^{30}$ 在 $W$ 的雅可比理想中。任意整线性形式 $\ell$ 的 $175$ 次幂中每个单项式至少有一个指数达到 30，所以有齐次整多项式 $A_j$ 满足

```math
        \Delta\ell^{175}=\sum_j A_j W_{X_j}.
```

故 $w_\ell=(A_j)_j/(\Delta\ell^{175})$ 为次数 $-5$ 的向量，在 $\ell\ne0$ 上有 $dW(w_\ell)=1$。除 $\Delta$ 外，系数没有引入额外的算术分母。

**投影和圆管。** 在包含定义数据的数域中，逐个有限素位工作，令 $R$ 为相应离散赋值环。必要时先作数域的有限扩张使剩余域足够大，在剩余域选择一般投影，再把系数提升到扩域的整数环。取三条整线性形式 $\ell_0,\ell_1,\ell_2$，使投影中心避开 $Z$ 的平坦闭包的特殊纤维。一般中心具有这个性质，因为特殊纤维维数为 2。由适当性，中心也避开一般纤维。于是

```math
   \pi_Z=(\ell_0:\ell_1:\ell_2):\mathcal Z\longrightarrow\mathbb P_R^2
```

是有限映射。事实上它拉回 $\mathcal O(1)$ 为超平面丛，不可能收缩曲线。令 $u=\ell_1/\ell_0,\ v=\ell_2/\ell_0$，$w_j=w_{\ell_j}$。

在复纤维上取从 $\mathbb P^2$ 拉回的光滑单位分解 $\rho_0+\rho_1+\rho_2=1$，从属于三个坐标图，并且仅依赖标准单纯形坐标

```math
       \frac{(1,|u|^2,|v|^2)}{1+|u|^2+|v|^2}.
```

例如把三个坐标分别过一个在小于 $1/10$ 时为零、在大于 $1/5$ 时严格为正的光滑截断函数后重新归一化。记 $w=\sum \rho_j w_j$。在 $Z$ 的解消上用

```math
              [X+t w(X)]
```

表示圆管，$t$ 在法线丛 $\mathcal O(6)$ 的小圆周上取值。由于 $w$ 次数为 $-5$，改变 $X$ 的局部代表只需相应地改变 $t$ 的局部坐标。又 $W(X+tw)=t+O(t^2)$，故此圆管与通常的留数圆管同伦。解消上用的是从光滑 $X_{\psi_*}$ 拉回的法线方向，不要求 $Z$ 本身光滑。

把 $\rho_1,\rho_2$ 暂作独立变量，置 $\rho_0=1-\rho_1-\rho_2$。将 $\eta_i$ 拉回并先取 $dt/t$ 的系数。余下的 4 形式只能有两条来自曲面的全纯微分和 $d\rho_1,d\rho_2$，因为曲面复维为 2。因此在三重交上得到

```math
    \sum_{a,b\ge0}\rho_1^a\rho_2^b\,
             \alpha_{ab}\wedge d\rho_1\wedge d\rho_2 ,
    \tag{16}
```

其中 $\alpha_{ab}$ 为代数 2 形式。实际代回单位分解后，$d\rho_1\wedge d\rho_2$ 的支集在三个坐标均不为零处。在圆周纤维积分中仅 $dt/t$ 的项有贡献，半径随底点的变化不会改变结果。

以下计数控制 (16) 的分母。在 $\ell_0=1$ 的图上，分子含 $dt$ 的 $t^j$ 项至多用 $j+1$ 个 $w_k$ 或其微分，其中额外一个来自 $dt$。另一方面，$W(X+tw)/t$ 的 $t^r$ 项对 $r\ge1$ 至多用 $r+1\le 2r$ 个。对常数项为 1 的幂级数取负整数次幂不引入分母。取留数只需总次数 $i$，故最多用 $2i+1\le9$ 个。这同时说明 $a+b\le9$，且 $6^4\Delta^9\alpha_{ab}$ 是三重交上整模型的相对正则微分在函数域中的像。

**微分的迹在有限素位的整性。** 对投影取函数域迹。这里需要说明整模型上正则 2 形式的迹在 $R[u^{\pm1},v^{\pm1}]$ 上仍正则，即使特殊纤维的投影不可分。只需在底环的每个高度一素理想处检验。局部化后底环为 DVR $A$，令 $B$ 为它在上方函数域中的整闭包。这是有限平坦的半局部 Dedekind 环，且泛点可分。原来的整微分可以拉到 $B$。

设该微分在函数域上等于 $a\,du\wedge dv$。在 $B$ 每个极大理想处，取局部完全交表示，生成元 $s_1,\ldots,s_l$，关系 $f_1,\ldots,f_l$。这种表示存在，因为源和底的局部环正则，在正则局部环中定义正则商的理想由正则序列生成。置 $D=\det(\partial f_i/\partial s_j)$。由 $df_i=0$ 解出各 $ds_j$ 后，$Da$ 仍整。对两个 $ds_j$ 的外积，这里用逆矩阵的二阶子式等于原矩阵的互补子式除以行列式，只需一个 $D$。

有限平坦局部完全交的不同理想局部由 $D$ 生成，故 $a$ 在逆不同理想中，$\operatorname{Tr}(a)\in A$。参见 Stacks Project 的 [不同理想公式](https://stacks.math.columbia.edu/tag/0BWB) 和 [迹对偶定义](https://stacks.math.columbia.edu/tag/0BW0)。由底环正规性，去掉上面的公分母后，迹形式的系数为整 Laurent 多项式。正规化的有限性也成立，因为这里的环是数环上有限型环的局部化。

**最后的积分。** 在分支和奇异像之外逐张求和，正好是上述域迹，删去的集合为零测集。把迹写成 Laurent 多项式乘 $du/u\wedge dv/v$。因 $\rho_j$ 仅依赖半径，两个角向积分给出 $(2\pi i)^2$ 乘常数项，方向有一个固定符号。剩下的径向积分为

```math
    \int_{\rho_1+\rho_2\le1,\ \rho_j\ge0}
       \rho_1^a\rho_2^b\,d\rho_1\,d\rho_2
           =\frac{a!b!}{(a+b+2)!}.
```

从原单纯形到截断后单纯形的映射保持各面，与恒等映射按直线同伦且保持边界，故次数为 1。这样 $11!$ 足以清去最后的分母，证明了 (15)。逐个素位选用不同的投影没有影响，因为所得常数项表达式都算同一个归一化周期。这个表达式只含代数运算及有理数，故 $K_i$ 与数域嵌入相容。

### 8.2　由共轭控制有理分母

设 (14) 成立。把 $Z$ 及其所有代数共轭都放在同一纤维上。若嵌入改变 $\psi_*$ 的符号，就改变一个齐次坐标的符号，这同时识别归一化有理形式和 $\theta$。对每个共轭，第 6 节截至 (12)、(13) 和 (11) 的论证都成立，无须分母假设。因此

```math
       K_i(Z^\sigma)=(2\pi i)^2
             \frac{d_0(Z^\sigma)}{8\kappa} H_i .\tag{18}
```

特别地 $K_i/K_2$ 对所有嵌入不变，故为有理数。又 $K_2^\sigma/K_2$ 是非零有理数，迭代有限次回到原数，故比值为 $\pm1$。这说明 $K_2^2\in\mathbb Q$。

令 $m=(L_0K_2)^2\in\mathbb Z\setminus\{0\}$。由 (15)，$m K_i/K_2=(L_0K_2)(L_0K_i)$ 是有理整数。因为 $\kappa$ 是两个整周的交数，$|\kappa|\ge1$。程序还验证了 $0<H_2<6$，所以

```math
        |m|\le\big( L_0\cdot 5\cdot6\cdot16\cdot36^2\big)^2
                   <10^{152}.
```

这比第 6 节所需的界更小。由此证明 (14) 是充分条件。

### 8.3　检验非零性的纯代数公式

当 $i=2$ 时，取得两条 $d\rho_j$ 已经要花去 $t^2$，所以只剩分子的首项。把其余两列理解为对曲面上两个切向量求值，在 $\ell_0=1$ 的局部代表上定义 2 形式

```math
   \beta(\xi,\eta)=12\psi_*^3 M^2
       \det\big(X,w_0,w_1,w_2,dX(\xi),dX(\eta)\big).
```

这里 $12\psi_*^3 M^2=(6\psi_*)\cdot 2(6\psi_* M)^2/36$ 来自 $\eta_2$ 的三阶极点系数。行列式利用了
$w\wedge(w_1-w_0)\wedge(w_2-w_0)=w_0\wedge w_1\wedge w_2$。
若 $\operatorname{Tr}_{\pi_Z}\beta=g(u,v)\,du/u\wedge dv/v$，上述积分直接给出

```math
       K_2(Z)=\pm\frac12\operatorname{CT}_{u,v} g(u,v).
       \tag{17}
```

所以只需寻找一张符合次数界、使这个常数项非零的曲面。这个要求仍有实质内容，例如来自环境空间的完全交给出零。判据本身没有保证这样的曲面存在。

## 9　十五条直线给出的曲面

现在构造满足 (14) 的曲面。设

```math
 u=\frac{\sqrt5-1}{2},\qquad v=\frac{\sqrt5+1}{2},\qquad
 \varepsilon_j=(-1)^{j-1}.
```

给无序对 $ij$（$1\le i<j\le6$）各指定一条直线 $l_{ij}$。下表的三元组 $(a,b,c)$ 表示齐次线性式 $ax+by+cz$，此节的 $x,y,z$ 都是平面坐标。写 $l_{ji}=l_{ij}$。


```math
\begin{array}{c|rc|rc|r}
 ij&l_{ij}&ij&l_{ij}&ij&l_{ij}\\ \hline
 12&(2,0,0)&13&(u,v,-1)&14&(u,-v,1)\\
 15&(v,-1,u)&16&(v,1,-u)&23&(u,-v,-1)\\
 24&(u,v,1)&25&(v,-1,-u)&26&(v,1,u)\\
 34&(0,2,0)&35&(1,-u,-v)&36&(1,u,-v)\\
 45&(1,-u,v)&46&(1,u,v)&56&(0,0,2)
\end{array}
```

这组直线来自正二十面体的反射平面。以下计算只用表中的具体系数。置

```math
 D=\prod_{i<j}l_{ij},\qquad P_i=\prod_{j\ne i}l_{ij}.
```

关键的多项式恒等式为

```math
 \boxed{\quad \prod_iP_i=D^2,\qquad
              \sum_{i=1}^6\varepsilon_i P_i^3=24\sqrt5\,D .\quad}
 \tag{19}
```

第一式按边计数。第二式可以直接展开，把 $u=v-1$、$\sqrt5=2v-1$ 代入后按 $v^2-v-1$ 取余，余式的全部系数为零。[certificate.py](certificate.py) 中的 arrangement 函数在整数多项式环中做此核对。

### 9.1　基点和提升

这 15 条线有 15 个二重点、10 个三重点、6 个五重点。可以对每两条线的系数向量取叉积，检查哪些线通过该点，再按经过的线集去重。三重点的三条边恰是一个完美匹配，五重点的五条边恰是同一个顶点的五条关联边。二重点不可能覆盖六个顶点。由此恰有 16 个共同基点，每个基点处都至少有两个五次式只含一条过该点的线作为因子，且这两条线不同。

令 $S_0$ 为在这 16 点吹起的平面，记直线拉回为 $h$，例外曲线为 $E_a$，且

```math
 \mathcal L=5h-\sum_a E_a,\qquad \mathcal L^2=9,\qquad
 K=-3h+\sum_a E_a .
```

$K$ 是典范类。除去公共例外因子后，$P_i$ 给出 $\mathcal L$ 的无基点线性系，因为上述两个一次项在每条例外曲线上无共同零点。因此映射 $S_0\to\mathbb P^5,\ p\mapsto[\varepsilon_iP_i(p)]$ 的像是曲面，否则自交数应为零。$D$ 取作 $3\mathcal L$ 的截面，在五重点处还多消失两阶。

把这个映射沿坐标平方映射拉回。在 $D\ne0$ 处选取满足下式的分支，其中 $i=\sqrt{-1}$，坐标下标用 $j$。

```math
             X_j^2=\varepsilon_jP_j,\qquad
             M=\prod_jX_j=-iD .
 \tag{20}
```

等式按局部齐次代表理解。由 $\prod\varepsilon_j=-1$ 和 (19)，射影意义下的 32 个平方根选择中有 16 个满足乘积条件。在 $\psi_*=4i\sqrt5$ 时

```math
       \sum X_j^6=24\sqrt5 D=6\psi_*M.
```

这正好给出 $z_*=\psi_*^{-6}=-1/512000$。

选取 (20) 的任一支配 $S_0$ 的几何不可约分支的闭包，取其光滑射影解消 $Y$。记两个映射为 $\pi:Y\to S_0$ 及 $g:Y\to X_{\psi_*}$，记像为 $Z$。所有方程都是代数数系数，故可在某个数域上定义所选分支和像。由平方映射的拉回关系，

```math
 2g^*\mathcal O(1)=\pi^*\mathcal L,\qquad
 4\deg(g:Y\to Z)\deg Z=9\deg\pi\le144 .
```

所以 $\deg Z\le36$。下面只需证明 $J_2(Z)\ne0$。

### 9.2　将三阶极点留数降到吹起平面

此节的 $B=3\mathcal L$ 表示除子类，$A$ 表示以下整矩阵，不再用作二次式系数。

```math
 A=\begin{pmatrix}
 1&2&3&4&5&7\\
 0&1&-1&3&-2&4\\
 2&-3&1&0&4&5
 \end{pmatrix},\qquad
 G_\alpha=\sum_{j=1}^6 A_{\alpha j}(4\sqrt5 D-\varepsilon_j P_j^3),
 \quad \alpha=0,1,2 .
```

三个 $G_\alpha$ 是 $B$ 的截面。第 9.3 节将证明它们在 $S_0$ 没有共同零点。因
$X_j W_{X_j}=6(\psi_*M-X_j^6)$，第 8 节的圆管计算可以在 $Y$ 上取

```math
       w_\alpha=\frac{(A_{\alpha j}X_j)_{j=1}^6}{6G_\alpha}.
```

这里分母拉回 $Y$，故 $dW(w_\alpha)=1$。这一步只用 (16) 的局部留数计算，不要求选择的覆盖来自线性投影。

更具体地，取与开集 $G_\alpha\ne0$ 从属的光滑单位分解 $\rho_\alpha$，并将它拉回 $Y$。在求 $J_2$ 时，圆管留数为一个固定非零常数乘

```math
 \frac{M^2}{G_0G_1G_2}
   \det\big(X,A_0 X,A_1 X,A_2 X,dX,dX\big)
      \wedge d\rho_1\wedge d\rho_2 .
 \tag{21}
```

$A_\alpha X$ 表示分量相乘的列向量，最后两列表示把导数分别作用于两个切向量。式 (21) 由 (17) 前的行列式公式得到，因 $w\wedge(w_1-w_0)\wedge(w_2-w_0)=w_0\wedge w_1\wedge w_2$，没有剩余的 $\rho_\alpha$ 因子。

在 $D\ne0$ 处，按行提出各 $X_j$，用 (20) 可将 $M^3$ 换成非零常数乘 $D^3$，并将 $d\log X_j$ 换成 $\tfrac12 d\log P_j$。改变局部齐次代表产生的公共对数微分由行列式中的全 1 列消掉。于是 (21) 中的亚纯 2 形式来自 $S_0$。

对每条边 $e$ 记 $c_e$ 为其 6 维关联行向量，两个端点取 1，其余取 0。记 $l_e=a_ex+b_ey+c'_ez$，定义

```math
 N=\frac1z\sum_{e<f}
  \det\begin{pmatrix}\mathbf 1\\ A\\ c_e\\ c_f\end{pmatrix}
  (a_e b_f-a_f b_e)\frac{D^3}{l_e l_f}.
 \tag{22}
```

上式是将两个 $d\log P$ 按 $d\log l_e$ 展开并取 $dx\wedge dy$ 系数得到的。分母 $z$ 正好来自射影面积形式
$\Omega_2=x\,dy\wedge dz-y\,dx\wedge dz+z\,dx\wedge dy$。
事实上该 2 形式与 Euler 向量的内积为零，因为每个 $P_j$ 都是五次的。故三个多项式系数是同一多项式 $N$ 乘以 $x,-y,z$。特别地 $N$ 为 42 次多项式。

在五重点处每项消失阶至少为 $3\cdot5-2=13$。三重点处每个 $P_j$ 的初项都是一次式，两个对数微分可先减去同一个 $d\log P_6$。初项的比只依赖一个射影方向，因此两个差的首项外积为零。于是 $N$ 在三重点的阶至少为 $3\cdot3-1=8$。等价地，在吹起图上约去公共例外因子后用相同的行列式就得到正则分子。故

```math
       N\in H^0(S_0,K+3B)=H^0(S_0,42h-8\textstyle\sum E_a).
```


由 (21)，$J_2(Z)$ 非零等价于

```math
 \left[\frac{N\Omega_2}{G_0G_1G_2}\right]\ne0
              \quad\text{于 }H^2(S_0,K).
 \tag{23}
```

这里用的是三个开集上的 Čech 上闭链在层上同调中的像。为说明等价性，乘 $d\rho_1\wedge d\rho_2$ 后积分，正是这个类的 Serre 迹乘非零常数。也可直接用单位分解作两次 Čech 到 Dolbeault 的转换，六个排列项合为 $2\sum_{\rm cyc}\rho_0\,\bar\partial\rho_1\wedge\bar\partial\rho_2=2\bar\partial\rho_1\wedge\bar\partial\rho_2$。因 $S_0$ 连通，$H^2(S_0,K)$ 一维，迹为同构。拉回 $Y$ 后积分乘 $\deg\pi$，再推到 $Z$ 时除以 $\deg g$，两者均非零。所有等式可先在环面上算，再利用正则性延伸。

### 9.3　有限域秩证书

下列计算只要在 $\mathbb F_{101}$ 上进行，取 $v=23,\ u=22$，满足 $v^2-v-1=0$。用 $V(d,m)$ 表示在 16 个点分别至少消失 $m$ 阶的 $d$ 次齐次式。对每一点选一个非零坐标置 1，另两个坐标为 $(a,b)$，单项式在此图中为 $X^iY^j$。约束矩阵在 $(r,s)$ 行的元素为

```math
          \binom ir\binom js a^{i-r}b^{j-s},\qquad r+s<m .
```

若超出次数就取零。下表由 [certificate.py](certificate.py) 逐行构造，所有约束矩阵都满行秩。


```math
 \begin{array}{c|c|r|r|r}
 d&m&\text{列数}&\text{秩}&\dim V(d,m)\\\hline
 12&2&91&48&43\\
 27&5&406&240&166\\
 30&6&496&336&160\\
 42&8&946&576&370\\
 45&9&1081&720&361
 \end{array}
```

对各空间的基分别乘 $G_0,G_1,G_2$，以普通单项式为坐标。另作三次秩计算。

```math
 \begin{aligned}
 \operatorname{rank}\big(\textstyle\sum G_i V(30,6)\big)&=361,\\
 \operatorname{rank}\big(\textstyle\sum G_i V(27,5)\big)&=369,\\
 \operatorname{rank}\big(\textstyle\sum G_i V(27,5)+\langle N\rangle\big)&=370 .
 \end{aligned}
 \tag{24}
```

解释从模素数回到特征零的步骤很重要。各点和直线在此素位处都有整坐标，16 个点化简后仍互异。约束矩阵有满行秩子式为单位，故在局部环上可以用它消元。核有自由基，模素数后给出整个核，故 (24) 中的秩在特征零下至少有表中大小。

第一式已达到 $V(45,9)=H^0(3B)$ 的维数，故乘法满射。由于 $\mathcal L$ 无基点，$3B$ 无基点，所以三个 $G_i$ 无共同零点。另一方面，前两行约束满秩意味着 $K+B$ 与 $K+2B$ 的高阶上同调为零。这可由平面上胖点的取值正合列得到，吹起后 $\mathcal O(-mE_a)$ 的直像是相应点理想的 $m$ 次方，高阶直像为零。

用三个 $G_i$ 的 Koszul 正合列扭上 $K+3B$，得到

```math
 0\longrightarrow K\longrightarrow (K+B)^3
 \longrightarrow (K+2B)^3\longrightarrow K+3B\longrightarrow 0 .
```

由刚才的消失性，特征零下

```math
 \frac{H^0(K+3B)}{\sum_i G_i H^0(K+2B)}
       \ \simeq\ H^2(K).
```

连接映射恰送 $N$ 到 (23) 的分式类，至多差一个符号，可在各 $G_i\ne0$ 上逐次除以 $G_i$ 验证。因右侧维数为 1，分母空间在特征零下恰为 369 维。第三个秩下界 370 因此严格证明 (23)。单看模素数下秩增加而不证明这个上界是不够的。

### 9.4　结论

式 (20) 已给出一张数域上的曲面，次数至多 36，式 (23) 和 (24) 证明它的 $J_2$ 非零。于是第 8 节的条件 (14) 满足。由 (8)、(7)、(4) 及留数恒等式 (3)，

```math
 \boxed{\displaystyle
 \sum_{n=0}^{\infty}\frac{(6n)!}{(n!)^6}
 \frac{(-1)^n(5418n^2+693n+29)}{6^{6n}80^{3n}}
       =\frac{128\sqrt5}{\pi^2}.}
```

证毕。


## 复核说明

在同一目录运行以下命令，保留 Python 的断言检查。

~~~sh
python -m pip install python-flint==0.9.0
python certificate.py
python verify.py
~~~

[certificate.py](certificate.py) 在整数多项式环和有限域上验证式 (19)、交点配置及式 (24)。[verify.py](verify.py) 只用 Python 标准库，复核区间、行列式和有理常数，包括 (10) 及 (8) 中两比值的误差界。两个脚本互相独立。搜索过程没有作为证明的假设。

还可以在另外两个素数处重复非零检验。在同一目录执行以下 Python 代码，三次秩应仍为 361、369、370。

~~~python
from certificate import arrangement, certificate
base = arrangement()
certificate(base, 109, 11)
certificate(base, 191, 89)
~~~

## 参考文献与定位

1. Jesús Guillera，[About a New Kind of Ramanujan-Type Series](https://www.plouffe.fr/simon/Citations/About%20a%20New%20Kind%20of%20Ramanujan-Type%20Series.pdf)。题目见式 (2–4)。
2. Lassina Dembélé、Alexei Panchishkin、John Voight、Wadim Zudilin，[Special Hypergeometric Motives and Their L-Functions: Asai Recognition](https://jvoight.github.io/articles/hgm-asai-061920.pdf)。表 2.10 的第 13 项列出本题超几何数据。
3. Phillip Griffiths，[On the Periods of Certain Rational Integrals I](https://www.cimat.mx/~luis/seminarios/Teoria-de-Hodge/period_integral_I.pdf)。用于超曲面留数与本原上同调的描述。
4. Nicholas Katz，[Another Look at the Dwork Family](https://web.math.princeton.edu/~nmk/dworkfam64.pdf)。用于 Dwork 族及其有限群作用的背景。
5. Stacks Project，[The Dedekind different](https://stacks.math.columbia.edu/tag/0BW0) 与 [A formula for the different](https://stacks.math.columbia.edu/tag/0BWB)。用于第 8.1 节的局部迹。
6. Yaoran Yang、Yutong Zhang，[Proof of a conjectural formula of Guillera](https://hexagonmath.org/pdf/2611.00880v1)。这是利用代数曲面处理同族第 15 项的先例。

本稿是一份计算辅助证明的研究草稿。程序检验文中指定的有限计算，解析延拓、上同调与迹的论证在正文中给出，尚未经独立同行评审。
