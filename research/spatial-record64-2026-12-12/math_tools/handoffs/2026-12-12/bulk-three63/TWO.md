# 两个普通圆已足够，按未读的标签协方差计费

本页加强 [REPORT (459)](REPORT.md)。取消比较式中的长圆微小位移及附加常数，仍不要求 \(J_R(t)\) 有先验上端。设 \(b=t/2,c=R-b\)，取 [SHIFT (436)](SHIFT.md) 的 \(m,s\)，并使用 [BRIDGE (420)](BRIDGE.md) 的原三圆混合证明。最后的上端只读两个普通圆各自生成的同一份有限报告。写
\[
 z=e^{-J_R(t)/2},\qquad v_0=\frac{1-z}{1+z},\qquad
           H_z=\mathcal J(P_{bb},P_{cc})=-2\log\int\sqrt{dP_{bb}dP_{cc}}.
\]
\(P_{bb}\) 与 \(P_{cc}\) 分别是时间 \(t\) 与 \(2R-t\) 的报告律。二者含相同分布的平移编号 \(j\in\{m,\dots,2m-1\}\)，两条报告带都从各自对径位置向一条指定臂的内部每端移动 \(j\) 格。给定编号，报告只读两带和独立种子。

**结论。** 置 \(D=s+1\)，
\[
                 \lambda=\frac{C(s^5\ell^6+D)}{m}.
\]
常数可统一增大。则在同一有限格上
\[
 \boxed{\quad
  J_R(t)\le\min\left\{
     2H_z+2\log(1+2\lambda),\
        H_z+4\operatorname{arsinh}\!\left(C\sqrt\lambda\,e^{H_z/4}\right)
                \right\}.
 \quad}                                                            \tag{466}
\]
取 (459) 的参数，\(\lambda=O(\sqrt\varepsilon\,s^5\ell^6)\to0\)。在固定物理盒上有任意共同的 \(H_z\) 有限上端时，第二式给 \(J_R(t)\le H_z+o_R(1)\)。这里 \(R\) 固定后才细化，可任意依赖该盒选择细度。第一式对无界响应亦只有趋零的加性项。这两项均不需要报告规则时间反向不变。

## 1　反向读另一条臂

固定一个 \(j\)。将 [SHIFT (437)](SHIFT.md) 的第一标签后验 \(r_j\) 改记为 \(a_j\)。在同一对移动缝上令
\[
     b_j=r_{+2j\varepsilon}(x_j,y_j),\qquad
                    v_j=E a_j^2,\quad u_j=E b_j^2 .
\]
\(b_j\) 的两核都**加长** \(2j\varepsilon\)，保留原分母再作差和比，公共倾斜取消。给定移动两缝，标签仍条件独立。确切地，联合测度上，条件密度的四份未归一权按如下两因子相乘
\[
 \frac{K_{i-2j\varepsilon}(x_j,y_j)}{\sqrt{Z_{2i}}}
       \frac{K_{l+2j\varepsilon}(y_j,x_j)}{\sqrt{Z_{2l}}},
                    \qquad i,l\in\{b,c\}.
\]
从原两缝到移动两缝的两个 \(j\) 步段按同一原核并入第二臂。故 \(a_j,b_j\) 分别为两标签的后验均值，
\(E a_j b_j=v_0\)。

第一臂剩余的内部全部坐标，连同其两个当前端片、第一标签和辅助种子，生成 \(\mathcal H_j\)。在这份信息中积分掉外部，第二标签的后验正是 \(b_j\)。当 \(j\) 增大时 \(\mathcal H_j\) 单调缩小。与 (437) 合并，
\[
 \begin{split}
    E|a_{j+1}-a_j|^2 &=v_{j+1}-v_j,\qquad
       E|b_{j+1}-b_j|^2 =u_j-u_{j+1},\\
         v_0\le v_j&\le1,\qquad v_0^2\le u_j\le u_0=v_0 .
 \end{split}                                                       \tag{467}
\]
最后的下端由 \(v_j u_j\ge(E a_j b_j)^2\) 得到，包含 \(v_0=0\)。特别
\(u_0-\inf_j u_j\le v_0(1-v_0)\le1-v_0\)。
这是另一方向的未用余量。该推导没有把温度变化当作平稳 Markov 步。

## 2　同一份报告估两个后验

由 [REPORT (458)](REPORT.md) 及其证明，同一报告 \(\mathcal T_j\) 同时满足
\[
 \begin{split}
  E\operatorname{Var}(a_j\mid\mathcal T_j)
                   &\le C s^5\ell^6(v_{j+1}-v_j),\\
  E\operatorname{Var}(b_j\mid\mathcal T_j)
                   &\le C s^5\ell^6(u_j-u_{j+1}).
 \end{split}                                                       \tag{468}
\]
第二行在 (431)、(453)、(458) 取 \(f=b_j,\ k=b_{j+1}\)。这是同一对移动缝及其同样内移一格的两片，\(k\) 仍然只读当前缝以外的原键。引理中的报告规则完全不读取所测试的函数。只用 (467) 的二次矩，不用额外的近圆代价。

令 \(\mathcal V_j\) 包含移动两缝及各自前后 \(D\) 格的全部原变量与辅助种子，不报告标签。按 (436) 两带均在原第一臂内。给定这两带后，内部段与外部段仍由两核分别积分，故两标签条件独立，后验为
\[
                 A=a_{j+D},\qquad B=b_{j-D}.
\]
确实第一段剩余长度为 \(i-2(j+D)\varepsilon\)，另一段为 \(l+2(j-D)\varepsilon\)。内部和外部的端点用的是不同的两对实际截面。两带的所有角变量及种子使报告成为 \(\mathcal V_j\) 的函数。

令 \(Y=(j,\mathcal T_j)\)，独立平移也合并进 \(Y\)。以 \(E[a_j\mid\mathcal T_j]\) 估计 \(A\)，以 \(E[b_j\mid\mathcal T_j]\) 估计 \(B\)。由 (467)–(468)、
\[
  \begin{split}
 \frac1m\sum_{j=m}^{2m-1}(v_{j+D}-v_j)&\le \frac Dm(1-v_0),\\
 \frac1m\sum_{j=m}^{2m-1}(u_{j-D}-u_j)&\le \frac Dm(1-v_0)
 \end{split}
\]
以及一步相应式，统一增大 \(\lambda\) 的常数可得
\[
 E\operatorname{Var}(A\mid Y)+E\operatorname{Var}(B\mid Y)
                                \le \lambda(1-v_0).                 \tag{469}
\]
对于所有报告坐标，先给定 \(j\) 做条件计算，再对 \(j\) 平均。

## 3　抵消两个混合分支

用 \(\pi\) 表报告 \(Y\) 在四分支混合下的边缘，写
\(a=E[A\mid Y],\ b'=E[B\mid Y]\)，
\(c_Y=E[AB\mid Y]-ab'\)。由两标签在 \(\mathcal V_j\) 下的条件独立性，
\[
 E c_Y=v_0-E[ab'],\qquad
             E|c_Y|\le\lambda(1-v_0)                               \tag{470}
\]
其中第二式用条件 Cauchy 和 (469)。取
\(\Sigma=(\sigma_1+\sigma_2)/2\)，则
\[
        E|E[\Sigma\mid Y]|^2=E|(a+b')/2|^2
                       \ge E[ab']\ge v_0-\lambda(1-v_0).
\]
\(\Sigma\) 在两个臂长不同的分支上都精确为零。用 \(p,q\) 分别表示 \(P_{bb},P_{cc}\) 对任一共同支配测度的密度，两种纯分支各有先验 \(1/[2(1+z)]\)，而混合的报告密度至少为 \((p+q)/[2(1+z)]\)。故
\[
   E|E[\Sigma\mid Y]|^2
       \le \frac1{2(1+z)}\int\frac{(p-q)^2}{p+q}
                           \le\frac{1-e^{-H_z}}{1+z}.
\]
最后用 (442) 后的 Cauchy 公式。代入 \(v_0=(1-z)/(1+z)\) 得
\(e^{-H_z}\le z(1+2\lambda)\)，即 (466) 第一项。这里已经完全去掉未知混合先验。

## 4　亲和度的一阶比较

由条件独立性及纯分支先验，改用 \(\pi\) 为支配概率，有
\[
 \begin{split}
 (1+v_0)\frac{dP_{bb}}{d\pi}&=(1+a)(1+b')+c_Y,\\
 (1+v_0)\frac{dP_{cc}}{d\pi}&=(1-a)(1-b')+c_Y .
 \end{split}                                                       \tag{471}
\]
记两个乘积为 \(p_*,q_*\)。它们非负且 \(p_*+q_*\le4\)，\(|c_Y|\le1\)。有
\[
  \sqrt{(p_*+c_Y)(q_*+c_Y)}
            \le \sqrt{p_*q_*}+\sqrt{5|c_Y|}
            \le 1-ab'+\sqrt{5|c_Y|}.
\]
最后一步由 \((1-ab')^2-(1-a^2)(1-b'^2)=(a-b')^2\)。积分 (471) 用 (470)，在 \(\lambda\le1\) 时
\[
  e^{-H_z/2}
     \le z+C\sqrt{\lambda z}.
\]
若 \(\lambda>1\)，也可直接用第一项的 \(e^{-H_z}\le z(1+2\lambda)\) 得此式。解关于 \(\sqrt z\) 的二次不等式，利用
\(\sqrt{1+x^2}-x=\exp(-\operatorname{arsinh}x)\)，得到 (466) 的第二项。

本页最终只需一个 \(P_{bb},P_{cc}\) 顺序桥，可直接用 [RESPONSE (461)–(465)](RESPONSE.md)。第一步经 \((u_b,v_c)\) 或 \((u_c,v_b)\) 作单臂交叉比，第二步只换余下的臂。长圆只在证明的混合和可选中间积分中出现。此处的 \(H_z\) 是两种不同时间周期上有限局部报告的负二倍对数亲和度，仍需独立上端。
