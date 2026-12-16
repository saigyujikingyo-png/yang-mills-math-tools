# 第 92 轮　实热谱的双向放大与热时间平均

本目录最强的单次普通迹条件如下。沿用第 89 轮同一原提取的相容第二层表及原相传递，
以普通真空为零，\(K(s,T)=\mathscr Z(s;T,T,T)\) 计完整 Gauss 迹及真实重数，\(m=T/s\)。
对于任意固定
\[
           \rho<\frac{3\pi}{\mathrm B(1/2,1/4)}
                     =1.797210352103\ldots ,
\]
当单个 \(m\) 充分大且有限时，
\[
  \boxed{\quad K(s,T)\le m^\rho
            \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0.\quad}
\]
普通热纯度至少 \(m^{-\rho}\) 亦充分。没有证明 Wilson 运行达到上端。

**主证明按以下顺序阅读。**

1. [ROOF](ROOF.md) 在所有形状上从大时长系数向下取首次接触。
   每只接触盒附近可以同时使用任意预定的有限双向倍率。
2. [TRIANGLE](TRIANGLE.md) 对同一枚素数的缝差取实拉普拉斯积分。
   在热时间的对数上作高斯平均，转动热时间，在原积分不收敛的区域以三圆定理传递端边误差。
   三角形的调和测度控制一个在非正实谱上有界的检验函数。
   两次反演反复提高同一实积分的费用，直至排除接触。
   实轴点值的读法也可参看 [INTEGRAL §1](INTEGRAL.md)。
3. [LIMIT](LIMIT.md) 给出这一类外部轮廓在上述预算下的精确障碍，
   [check.py](check.py) 用有理数核验门槛及 \(\rho=1.797\) 的一套参数。

**固定秩的独立检验。** [RANK](RANK.md) 给第 88 轮半缝法的多项式精度版本。
任意预定有限次倍距都能保留同一个 \(k\)，初始所需的负对数误差为 \(O_n(\log(k+1))\)。
如果只用原来孤立的有号谱输入，并要求末误差仍线性依赖起始误差，
两份各 \(k\) 项的正整数谱给 \(192^{-1}(17/16)^{k-3}\) 的必要放大。
[RANK (K5)](RANK.md) 还直接给尾和反例。任意固定 \(C\ge1\)，
后列按整数重数恰有 \(k\) 份热权，前列第 \(\lfloor Ck\rfloor\) 份以后的尾和
仍可比 \([1,2]\) 上全部分数幂和的最大误差大 \(e^{k/100}\) 倍。
这两类反例均只约束孤立的谱输入。该页没有将固定次数随意换成无穷多次。

主证明不使用复长度上的标记谱。以下另保留一条只向小形状移动的路线，
供交叉检查首次接触与积分反演。两条路线的 \(s,\ell,d\) 等参数各自独立。

## 备选路线　同一条缝差的拉普拉斯积分可以反复加强

沿用[第 89 轮实表与原相传递](../physical-seed89/SOURCES.md)及
[第 91 轮实标记动力学](../physical-barrier91/SPECTRUM.md)的前提。
取**同一提取的一张第二层相容实表**，\(K(s,T)=\mathscr Z(s;T,T,T)\) 是以普通真空为零的完整 Gauss 迹，
\(m=T/s\)。保留全部真零能、整数重数和中心扇区。得到条件定理
\[
 \boxed{\quad m\ \text{充分大且有限},\qquad K(s,T)\le m^{4/3}
       \quad\Longrightarrow\quad \inf_{\xi}\Delta_\xi>0.\quad}               \tag{1}
\]
其中 \(\xi\) 遍历原提取的指定支撑相。等温热概率的平方和至少 \(m^{-4/3}\) 也足够，
因为 \(K(2s,T)\le K(s,T)\)。只需一处普通迹。起始倍率没有数值化。
**没有证明四维 Wilson 运行达到此上端。**

原有的正谱检验把实轴上缝差小，变成换轴后高正谱的总量上端。
这里同一检验再除以一个一次因子，多读出缝差的拉普拉斯积分。
缝差在原热时间逐项非负，故这项新读数能给下一轮检验提供更小的实轴误差。
实轴误差和上轮积分分别控制驻点左、右两侧。右侧直至无穷均无需重启截断。
这使一个固定正实点足以完成整轮。

## 1　证明顺序

* [INTEGRAL](INTEGRAL.md) 建立积分、热能下端和有理缝的递推。
  其中保留实轴积分路径的简版，单独给出任意固定
  \[
         \rho<3-\frac{9\pi}{4\mathrm B(1/3,1/2)}
             =1.3196230495\ldots
  \]
  的普通热迹充分幂。这个版本无须复长度上的标记谱求和。
* [CUBIC](CUBIC.md) 以三次方程的根控制所选复谱乘积的角度。
  背景矩形表、行列式和切分取限仍用第 91 轮。
* [ARC](ARC.md) 计算倾斜积分可付的增量。右半平面的 Poisson 积分把它变成实点上的严格收益。
  这一步给 (1) 的 \(4/3\)。
* [check.py](check.py) 用有理下界验收角度、积分、首末数值和两轴竖线。
  这里的检验针对证明中的有限算术。原表、整数缝和逐相传递用上游的纸面结论。

## 2　一次重启的几何

以下给足 (1) 所需的参数和依赖。把本次 \(T\) 作单位，记
\[
 \rho=4/3,\quad p=\rho+10^{-5},\qquad b=3-\rho-2\cdot10^{-5},
 \qquad b_2=b-1,\qquad L=\log m,\quad \ell=bL,\quad s_*=0.8001 .
\]
特别 \(p/b<s_*\)。取 \(0\le\delta\le\rho-1\)，本次输入 \(K\le m^{1+\delta}\)。
[第 91 轮动量窗](../physical-alias91/README.md) 给原单位立方上全部非零整数动量的能量下端 \(c_*mL\)，
\(c_*>0\) 可依赖 \(\rho\)，对本段 \(\delta\) 统一。任一给出这个下端的动量窗均可代用。

按 [RESTART §1–2](../physical-barrier91/RESTART.md) 及
[SLIT §1–2](../physical-barrier91/SLIT.md) 做三次放大。参数如下。
先定 [INTEGRAL](INTEGRAL.md) 的有限次数 \(N\)，再取足够小的 \(0<a<10^{-5}\) 和足够接近 \(1/3\) 的 \(0.3333<\gamma<1/3\)，令
\[
 C=a^{-(N+4)},\quad \varepsilon=10^{-7},\quad R_*=m^\varepsilon,\quad
 \sigma=\varepsilon(1-3\gamma)>0,\qquad \theta=\sigma/10.
\]
第 \(j\) 步允许 \(j\) 根空间边在 \([1,R_*]\) 且最长与最短比不超过 \(C\)，其余空间边为 1。
体积为 \(V\)，令 \(t_j=A_j V^{\beta_j}/m,\ B_j=m^{1+\delta+(j-1)\theta}\)。

| \(j\) | \(\beta_j\) | \(A_j\) | 所求 \(t_j H_j/L\) 下端 |
|---:|---:|---:|---:|
|1|1|2|\(\min(c_*/4,1/2)\)|
|2|.99|\(10^{80}C^{10}(1+1/c_*)\)|\(b_2\)|
|3|\(\gamma\)|\(10^{80}C^{10}A_2\)|\(b\)|

\(H_j\) 只看这 \(j\) 根可变边上至少一枚标记非零。另求 \(\mathscr Z(t_j)\le B_j\)，
第一步允许 \(2B_1\)。[POWER (26)–(28)](../physical-soft90/POWER.md) 仍适用。
具体地，固定另两空间边 \(Y,Z\)，每根变动轴的两轴面积减法及预算为
\[
 g(v)=vYZ[P(\infty,v,Y,Z)-P(\infty,\infty,Y,Z)],\qquad
   0\le g(v)\le3L,\quad |v g'_\pm(v)|\le6L\qquad(v\ge1/C).
\]
用左端 \(m^{-1/2}\) 逐根比较，因 \(C\) 固定，末时长 \(O_C(R_*^3/m)=o(m^{-1/2})\)，
从 \(K\le m^{4/3}\) 出发迹的额外乘子为 \(1+o(1)\)。这给第一步和其余步最长边 \(\le C^2\) 的严格迹上端。

在后两步的每只形状，用上一层的预算，按 [RESTART §2](../physical-barrier91/RESTART.md) 给出全部非零角的共同值，
再按真实整数标记选择避开该标记的素数 \(1/(32t_j)<q\le1/t_j\)。
两步均有 \(q>m^{.999998}\) 和
\[
 j\cdot .999998-p-(b-3+j)\ge 4\cdot10^{-6}.
\]
因此只要普通迹 \(\le B_j\)，就有表中标记下端。若迹能达到 \(B_j\)，
在 \(\mathscr Z(t_j)\ge B_j\) 的紧集上取体积最小点，沿等比例缩至小盒的连续性给等号。
可变最长边 \(X>C^2\)。缩短它到 \(wX\)，\(a^{N+3}\le w\le1\)，仍在允许形状内，
最小性给整段的迹和能量上端、下端。

第二步沿用 [POWER (36)–(44)](../physical-soft90/POWER.md) 的竖线。
取 \(h=100,\ h'=100-a,\ r=9\)。在 \(0<x<.01\) 有 \(b_2(x^{-.99}-1)>94 b_2\)，
在 \(.01\le x\le1\) 有 \(x^{.01}>.95\)。故短段费用下端超过
\(15>r\pi/2+a h'+.004\)，长段 \(h'-p+1>15\)。
在 \(1/2\le z\le p\) 有 \(r\sqrt{2z/h}>z+.01\)，只需核对两端。
故换轴谱上 \(\lambda_i\ge1/2\) 的总热权为 \(o(B_2)\)，与左差商下端 \(.99b_2-o(1)>.6\) 矛盾。
第一步以后的交叠角比较都保留短边相位。

## 3　第三步的一枚固定素数

取上述第三步首次接触盒，最长边记 \(X\)，余两边 \(Y,Z\)，\(t=t_3,\ B=B_3\)。
固定任一 \(1/(32t)<q\le1/t\) 的素数。
对 \(a^N\le U\le1\) 令 \(t_U=tU^\gamma\)，
下式右侧能级和动量都在**同一只**空间 \((UxX,Y,Z)\)。
\[
\begin{split}
 P_U(x)&=\sum_i e^{t_U[g(UxX)-E_i]},\\
 Q_U(x)&=\sum_i e^{t_U[g(UxX)-E_i]}\cos(2\pi n_{i,X}/q),\\
 D_U(x)&=P_U(x)-Q_U(x)\ge0 .
\end{split}                                                               \tag{2}
\]
这里 \(P_U\) 与压强 \(P\) 的含义按参数区分。对 \(a\le x\le1\)，由上节有
\[
 \mathscr Z(t_Ux^\gamma;UxX,Y,Z)\le B,\quad
 t_U x^\gamma E_i\ge\ell\ \ (\mathbf n_i\ne0),\quad
 D_U(x)\le 3B e^{-\ell(x^{-\gamma}-1)}.                                \tag{3}
\]
这一步的首个标记下端已逐形状、逐标记完成选素数。以下比较不更换 \(q\)。

按 [SLIT (26)–(29)](../physical-barrier91/SLIT.md) 作三维交叠角反演。
任一非零 \(\mathbf r\bmod q\) 的普通热权 \(W_{\mathbf r}\) 满足
\[
   W_{\mathbf r}\le q^{-3} D_U(x)+O(m^{-100}) .
\]
只需把所有非零角的共同值取为沿 \(X\) 正反缝的平均，零角与它相差
\(e^{-t_Ug(UxX)}D_U(x)\)。所用 \(u=qt_U\ge a^{N\gamma}/32>1/C\)，
将上一步的固定短边改为 \(u\) 用倍率 \(2C\) 仍足够。
任一换轴边 \(X'\ge X/C\)，余两根至多 \(X\)，其第二步时长 \(v\) 满足
\[
  (X'/q)/v\ge (A_3/A_2) C^{-1-3\gamma}X^{1+3\gamma-1.98}.
\]
故去掉旁观非零标记的误差在整个参数段统一为 \(O(m^{-100})\)。
反演给两个不同的结果
\[
 \begin{split}
  e^{-t_U E_i}&\le q^{-3}D_U(x)+O(m^{-100})\quad(q\nmid n_{i,X}),\\
  \sum_{q\nmid n_{i,X}}e^{-t_U E_i}&\le D_U(x)+O(m^{-97}).
 \end{split}                                                             \tag{4}
\]
第二行在余类上求和，未逐编号重复计误差。

用 \(X\) 作时间，得实谱
\[
 P_U(x)=\sum_i e^{\ell x\lambda_i},\qquad Q_U(x)=\sum_j\chi_j e^{\ell x\nu_j},
 \qquad |\chi_j|\le1 .
\]
每个 \(U\) 有各自的谱。原 (28) 的换轴估计给
\[
 \lambda_i\le p/b<s_*,\quad P_U(1)\le(1+o(1))B,\quad P_1(1)\ge B,\quad
 \sup_j\nu_j\le o(L^{-2}),\qquad \sum_j e^{a\ell\nu_j}\le4 B_2=o(B).        \tag{5}
\]
确实 \(\ell\nu_j=(UX/q)[g(u)-E_j(u,Y,Z)]\)，上节的换轴时长预算在 \(x=a\) 亦成立。
每个 \(\lambda_i\) 的上界用它至少出现一次。现在 (2)–(5) 即供 [INTEGRAL](INTEGRAL.md) 使用。

## 4　回到原支撑相

[积分矛盾](INTEGRAL.md) 排除第三步首次接触。取 \(R_*\) 的立方，恢复原长度单位，
\[
  T'=R_* T,\quad s'=A_3 R_*^{3\gamma}s,\quad m'=m^{1+\sigma}/A_3,\qquad
  K(s',T')\le m^{1+\delta+2\theta}.
\]
对充分大的 \(m\)，有 \(m'\ge m^{1+\sigma/2}\) 且
\((1+\sigma/2)(1+\delta-\theta)>1+\delta+2\theta\)。
按 [RESTART §4](../physical-barrier91/RESTART.md)，下次用
\(\max(0,\delta-\theta)\)，至多 \(\lceil(\rho-1)/\theta\rceil\) 次降至零，
再一次得 \(K_{\rm end}\le m_{\rm end}/2^{23}\)。
同一张表上至此只走了有限个物理尺度。最后由
[LINEAR (1)](../physical-seed89/LINEAR.md) 与
[原格低窗计数 (73)](../../2026-12-12/physical-cooling85/RANK.md) 给
\(\Delta_\xi\ge3/(2^{19}s_{\rm end})\)。这里没有把某个辅助矩形上的能量直接当作相内粒子质量。
