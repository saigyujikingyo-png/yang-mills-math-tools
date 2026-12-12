# 用长矩形的前缀和把大热窗提高到 η 小于一

本页接续 [SHELL](SHELL.md)，只改其中一个线性余项的估计，并把有限次展开取到适当深度。所需输入是 [PRODUCT (9)](../strip-tilt59/PRODUCT.md) 的真实矩形矩界。在本页只用两个边长均为 \(O(\beta^{1/4})\) 的矩形，第 4 节另给一个在这个较小范围适用的独立证明。

## 1　结论与参数

取 \(R=\lfloor\beta^{1/4}\rfloor\)，保持 [SHELL §1](SHELL.md) 的原场、外部条件 \(\mathcal E_p\) 及其原面 \(p\)。对固定紧连通矩阵群及表示，所有固定 \(1\le m<\infty\)，
\[
  \left\|E[\beta s(U_p)\mid\mathcal E_p]-g/4\right\|_m
                         \le C_{G,m}\beta^{-1/2}\log^2(2+\beta).
                                                                    \tag{124}
\]
同一上界适用于 [SHELL (123)](SHELL.md) 的全部颜色矩阵。对任一固定紧连通半单矩阵群及任意固定有限组不可约表示，
\[
   E\left| E[\chi_\pi(U_p)\mid\mathcal E_p]-E\chi_\pi(U_p)\right|^2
                     \le C_{G,\pi}\beta^{-3}\log^4(2+\beta).        \tag{125}
\]
故 [WILSON (20)](../grid-innovation/WILSON.md) 的条件可改为任意固定 \(\eta<1\)。也允许
\[
                       N e^{-4ct}\log^4(2+\beta)=o(\beta^3).
                                                                    \tag{126}
\]
该页的 \(L^\epsilon\le N\le L^4\) 保持，所选图为原细格的子图。

## 2　轴规边沿直线的部分和

在 [SHELL §2](SHELL.md) 同一棵轴树上，取任意一条正向直线段 \(\gamma\) 在该盒中，长度至多 \(2H\)。树路到起点后再追加这段，与通向终点的树路比较，至多把该段移过三个后续坐标段。每一步对应一张长矩形的边界，乘积中可有共同路径作共轭。故由 [PRODUCT (9)](../strip-tilt59/PRODUCT.md) 及群距离三角不等式，所有这样的线段及其每个前缀均满足
\[
           \left\|I-\prod_{e\in\gamma}V_e\right\|_m
                                  \le C_m R/\sqrt\beta.
                                                                    \tag{127}
\]
这里 \(H=20(J+3)R\)，\(J\) 是固定整数。某一后续坐标段为空时，相应矩形无需出现。只用了任一确定线段上的矩，没有在读过原场后选择最大线段。

令 \(V_{<e}\) 是该线段到 \(e\) 前的精确前缀积。对恒等式
\[
 \prod_{e\in\gamma}V_e-I
     =\sum_{e\in\gamma}(V_e-I)+
                    \sum_{e\in\gamma}(V_{<e}-I)(V_e-I)
\]
应用 Lie 正交投影，并在第二项按 (127) 与 [SHELL (109)](SHELL.md) 取 Hölder，得
\[
    \left\|\sum_{e\in\gamma} A_e\right\|_m
       \le C_m\left[\frac{R}{\sqrt\beta}
                       +\frac{R^{5/2}}{\beta}\right]
       \le C'_m R/\sqrt\beta .                                    \tag{128}
\]
这一步没有把非交换路径积直接当成李代数和。

## 3　线性余项、一次修正及平方

写 \(b=d^*(e_p-dh_p)\)。[SHELL (108)](SHELL.md) 给 \(b\) 支撑于过渡环，每个系数至多 \(C R^{-5}\)，每个方向的最近邻差分至多 \(C R^{-6}\)。后者用同一光滑截断多求一次差分，势的三阶差分由该页的 Fourier 分割得到 \(O((1+|x|)^{-6})\)。每条轴线上系数的端值加总变差至多 \(C R^{-5}\)。沿每条线作 Abel 分部求和，使用 (128)，再加至多 \(C R^3\) 条线，得到
\[
                   \|\langle b,A\rangle\|_m
                                  \le C_m R^{-1}/\sqrt\beta .
\]
因此 [SHELL (115)](SHELL.md) 可改为
\[
       \|\sqrt\beta E_{p,a}\|_m
         \le C_m\left(R^{-1}+\frac{R\log(2R)}{\sqrt\beta}\right)
                       \le C'_m\beta^{-1/4}\log(2+\beta).
                                                                    \tag{129}
\]
对平移本 \(E_{f,a}\) 同样成立。另一项来自 \(F_f-(dA)_f\) 的二次误差与 \(\|d h_p\|_1\)，没有用 Abel 操作改变这一项。

此时 \(\theta=R^{3/2}/\sqrt\beta=O(\beta^{-1/8})\)，在 [SHELL (116)](SHELL.md) 取 \(J=1\)，即
\[
               F-YS=E+BE+(BY)S+B^2F .
\]
归一化 \(B^2F\) 的 \(m\) 范数至多 \(C_m\theta^2=O_m(\beta^{-1/4})\)，\(BE\) 至多 \(C_m\theta\) 乘 (129) 上界。[SHELL §5–6](SHELL.md) 的修正场界在 \(k=1\) 给
\[
 \|\sqrt\beta(BY)_{p,a}S\|_m
       \le C_m\left[R/\sqrt\beta+
               \sqrt{R\log(2R)/\beta}+\beta^{-1/4}\sqrt{\log(2R)}\right].
\]
所以总残差归一化后至多 \(C_m\beta^{-1/4}\log(2+\beta)\)。

核对平方恒等式的接触项还需一步。直接使用 [SHELL (110)](SHELL.md) 的 \(O(w)\) 会在此处失去指数，其中 \(w=\sqrt{R/\beta}\)。实际沿**同一个**单位颜色方向 \(T\)，有
\[
 \|Y_{p,T}F_{p,T}-(d h_p)_p\|_m+
  \|Y_{p,T}^2 S-\|d h_p\|_2^2\|_m
                               \le C_m(w^2+\beta^{-1}).              \tag{130}
\]
证明固定一个面的当前 \(V\)，沿各边 \(e^{t h_e T}V_e\) 的路径，面乘积写成
\[
            P(t)=\left(\prod_{j=1}^4 e^{t a_j T_j}\right)P(0).
\]
\(a_j=\pm h_e\)，\(T_j\) 为 \(T\) 经原面的一段前缀伴随变换后的单位向量，反向边的前缀包括自身。记 \(z=\sum_{e\in f}|V_e-I|\)，则 \(|T_j-T|\le C z\)。有
\[
 \langle T,T_j\rangle=1-\tfrac12|T_j-T|^2,\qquad
 \langle T_i,T_j\rangle=1-\tfrac12|T_i-T_j|^2 .
\]
又因 \(T^*T\) 为 Hermitian，\(P\) 酉，
\(\big|\langle T,T(P-I)\rangle\big|\le C|P-I|^2\)，由
\((P-I)+(P-I)^*=-(P-I)^*(P-I)\) 得到。因此
\[
 \left|\langle T,P'(0)\rangle-\sum_j a_j\right|
    \le C\left(\sum_j |a_j|\right)(z^2+|P-I|^2).
\]
同理 \(P''(0)\) 是 \(T_i T_j P\) 的加权和。先令 \(P=I\) 取实迹，得到方向内积，差为 \(O(z^2)\)。剩下 \(T_iT_j(P-I)\) 先换成 \(T^2(P-I)\)，多付 \(O(z|P-I|)\)；\(T^2\) 为 Hermitian，再付 \(O(|P-I|^2)\)。故面作用二阶误差至多
\(C(\sum_j a_j^2)(z^2+|P-I|^2)\)。按 (109) 取矩及 \(\sum h_e^2\le C\) 求和得 (130)。目标面框架的共轭导数仍按 [SHELL §2](SHELL.md) 消去。

现在 (130) 的 \(w^2=O(\beta^{-3/4})\)，小于残差平方的上端。用 [SHELL (111)](SHELL.md) 及该页第 7 节的颜色极化与特征标展开，即得 (124)–(125)。对 (126)，在 [WILSON §2](../grid-innovation/WILSON.md) 记远壳向量为 \(b\)，由 (125)
\[
                E[\lambda^2\|b\|^2]\le
                         C N\lambda^2\beta^{-3}\log^4(2+\beta)=o(1).
\]
令 \(d_\beta\to0\) 且上式右端为 \(o(d_\beta)\)，在事件
\(\lambda^2\|b\|^2\le d_\beta\) 上截取。保留指示后的两份远壳内积乘 \(\lambda^2\) 至多 \(d_\beta\)。其余交叉项仍按颜色分盒，所需颜色数 \(O(R^4)\) 只为固定幂，故原证明成立。

## 4　不依赖长矩形全范围推广的独立检查

本节单独用 [LINEAR §1–2](../strip-tilt59/LINEAR.md) 及 [SKELETON (32)](../bulk-next58/SKELETON.md) 证明 (127) 所需的范围，便于交叉复核。以 \(m\) 为空间直线路径长度，\(k\) 为时间间隔。取路径有序积的一个实坐标 \(f(X)\)，它是 \(m\) 个矩阵的多线性函数。两组酉矩阵的直线插值各项的算子范数至多一。故在该线段上
\(\|\nabla f\|\le C_G\sqrt m,\ \|\operatorname{Hess} f\|\le C_G m\)，后者逐个二次偏导块加和得到。

在 LINEAR 的实高斯特征中每个点取自己的
\(u_X=\lambda\nabla f(X)/(2\beta)\)，依该页构造 \(a_X,b_X\)。写
\(D(X,Y)=\sum_{e\in\text{路径}}|X_e-Y_e|^2\)，则精确公式为
\[
 \begin{split}
 \log\frac{\langle a_X,b_Y\rangle}{\mathcal K(X,Y)}
     &=\beta (u_X+u_Y)\cdot(X-Y)+\tfrac\beta2|u_X-u_Y|^2,\\
 \log\frac{\langle a_X,a_Y\rangle}{\mathcal K(X,Y)}
     &=\beta (u_X-u_Y)\cdot(X-Y)+\tfrac\beta2|u_X+u_Y|^2 .
 \end{split}
\]
\(b,b\) 的第一项改负号。第一行下界为
\(\lambda(f(X)-f(Y))-C|\lambda|m D(X,Y)\)，第二行与 \(b,b\) 行上界为 \(C|\lambda|m D(X,Y)+C\lambda^2 m/\beta\)。

说明未投影迹的同侧费用。写 \(Z=\sum_{j<L}D(X_j,X_{j+1})\)，它是该整圈矩形带上原电面作用的两倍。未投影迹归一化恰为给定全部时间 Polyakov 乘积为一的条件期望。对 \(0\le\zeta\le c\beta\)，
\[
                 E_{\rm 未投影}e^{\zeta Z}
                    \le \exp(C\zeta mL/\beta+o(1)).
\]
将 \(Z\) 分成两个等长半圈，先用 Cauchy。给定某半圈电面观测时，在另一半圈按 [LINEAR §1](../strip-tilt59/LINEAR.md) 的奇偶安排，每站取至少 \(\lfloor L/4\rfloor\) 根不共面的时间键。给定其余边，该半圈观测与这些键无关。全部时间乘积在单位元的联合条件密度仍至多
\(\exp(C L^3(1+\beta)^C e^{-cL/(1+\beta)})=e^{o(1)}\)，实际无条件密度在此至少一。故对每个半圈的正观测，未投影期望只比原期望多 \(e^{o(1)}\) 的因子。再用 [SKELETON (32)](../bulk-next58/SKELETON.md) 按 \(\zeta/\beta\) 插值即得。两个半圈端片即使共用部分空间边也不影响所选的时间键。

令 \(Z_k\) 为前 \(k\) 步的相应和，\(\Delta f=f(X_0)-f(X_k)\)。取 \(|\lambda|m\le c\beta\)。在 [LINEAR §2](../strip-tilt59/LINEAR.md) 的 Schatten Hölder 中以 \(a,b\) 交叉核的逐点下界代入正的迹积分，以同侧上界估计两份 \(L\) 次迹。得到
\[
   E_\mu e^{\lambda \Delta f-C|\lambda|m Z_k}
          \le \mathcal R_L^{k/L}
              \exp\left[Ck\lambda^2m/\beta+Ck|\lambda|m^2/\beta+o(1)\right].
\]
Cauchy 配另一份 \(E_\mu e^{C|\lambda|m Z_k}\)，后者直接用形状矩估计，故
\[
 E_\mu e^{\lambda\Delta f/2}
         \le C \exp(Ck\lambda^2 m/\beta+Ck|\lambda|m^2/\beta).
\]
取两种符号以及
\(|\lambda|=c/(\sqrt{km/\beta}+km^2/\beta)\)，得到任意固定 \(l\) 的
\[
       \|I-U_{k,m}\|_l\le C_l(\sqrt{km/\beta}+km^2/\beta).
\]
这里把 \(f\) 遍历固定有限个环境实坐标，并用端点有序积差的弦长等于闭矩形的弦长。特别 \(k,m\le C_0\beta^{1/4}\) 时得到 \(O_{C_0,l}(R/\sqrt\beta)\)，足够 (127)。本节仅为本页所需阶数的独立检查。
