# 固定正窗上的有限有理滤波

[共同输入 (57)–(58)](INPUT.md) 把逆放在左侧。不能用右侧的可见性替代任意滤后标量的可见性。这里提供两个用法。第一个在同一窗内估计**两侧可分别选试量**的有序括号，第二个始终只读 (58) 中成对的逆与原向量，有限项的和保住系数一。均在 [ST1–4](WINDOW.md) 所用的同一原律、同一 \(a,b,\chi\) 上取值。

## 1　任意两列的误差

在 \(E=Z_*H_1\) 的 \([a,b]\) 精确梯度窗上，令 \(s=\sqrt\chi,\ m_p=\max_{e\in p}s_e\)。对点规不变标量的梯度定义
\[
 Tv=(s\nabla v,\sqrt2 s v,(\sqrt{\beta(c_p)_+}m_p C_p(v))_p),
 \qquad P(v)=\|Tv\|^2 ,
 \quad {\cal B}(v,y)=-\beta E_\rho\sum_p\operatorname{Im}P_p\cdot J_p(v,\chi y).
\]
这里 \(s\nabla v\) 在输出行乘 \(s_e\)。由 [N7、11、14](../physical-noether168/MIXED.md)，取
\(\delta_\beta=C(\beta^{-1/8}\log\beta+\sqrt\beta/R)=o(1)\) 有
\[
 \boxed{\quad
 |{\cal B}(v,y)-\langle Tv,Ty\rangle|
 \le\delta_\beta\sqrt{P(v)}\,\|y\|+
        {\beta\over Z_*}\|E v\|\,\|y\| .
 \quad} \tag{ST11}
\]
即先将 (57) 左端写成 \((\beta/Z_*)\langle E v,\chi y\rangle\)，分部得 \(A_{1a}+A_{1b}+A_2+A_3+A_4\)。其中 \(A_{1b}\) 按 \(d\chi=2s\,ds\) 付 \(2\|s\nabla v\|\|(ds)y\|\)。\(A_3\) 的差按
\(|\chi_e-m_p^2|\le C m_p/R\) 及每边入六面支付。ST11 的误差不要求小于 \(\beta/Z_*\)。
进一步有
\[
 \begin{split}
 P(v)&\le C(1+\beta) \|v\|^2,\\
 P(v)&\ge(122/39-o(1))\langle v,\chi v\rangle-o(1)\|v\|^2 ,\\
 P(v)&\ge(32g_4+2)\langle v,\chi v\rangle+
        \|\textstyle\sum_i(sv)_i\|^2-o(1)\|v\|^2
 \qquad\text{若采用 BA6}.
 \end{split}\tag{ST12}
\]
第一行由 \(\|\nabla v\|^2\le(24+b/Z_*)\beta\|v\|^2\) 及有限入射，第二行用 N6，第三行用 N14 后的 \(P_0\) 比较以及 \(2xy\le\eta x^2+\eta^{-1}y^2\)。第三行选正正有向面的左下基点。\(g_4\) 见 [BA5](../physical-balance165/README.md)。

取 \(\mathcal U\) 如 ST1，小写 \(u=\mathcal U z\)。在 \(\langle u,\chi u\rangle\ge\gamma |z|^2\) 的同一系数空间，\(\|u\|^2\le b|z|^2\)。令 \(W\) 是整个平移不变精确梯度窗，定义 \(L:W\to W\) 满足
\(\langle v,Ly\rangle={\cal B}(E^{-1}v,y)\)。则
\[
 \|L u\|\ge {{\cal B}(u,u)\over b\|u\|}
 \ge {(122/39)\gamma-o(1)\over b^2}\|u\| .
 \tag{ST13}
\]
用左探针 \(E u\) 即得。因此正失配支需要 \(L\) 至少 \(\Omega(X)\) 个奇异值超过一个固定正数。这里没有把 \(E u\) 当成同批可见标量的梯度像，也未断言 \(\mathcal U^*L\mathcal U\) 正定。

## 2　原配对、同一批方向、有限项

取 \(l>0\)，
\[
 C_l=(1-lE)(1+lE)^{-1},\qquad
 \rho_l=\max_{\lambda=a,b}|(1-l\lambda)/(1+l\lambda)|<1 .
\]
可取 \(l=1/\sqrt{ab}\) 使 \(\rho_l=(\sqrt b-\sqrt a)/(\sqrt b+\sqrt a)\)。给定有理上下端也可直接取有理 \(l\)，无需最优。选一个固定的 \(d>1\) 使 \(d\rho_l^2<1\)。置
\[
 y_j=C_l^j u,\quad r_j=\sqrt l(y_j+y_{j+1}),\qquad
 u_j=(y_j-y_{j+1})/\sqrt l=E r_j,\quad j=0,\ldots,k-1.
\]
每一项 \(d^j {\cal B}(r_j,u_j)\) **就是** (58) 在同一固定窗、输入 \(d^{j/2}u_j\) 时的 \(-A_4\)。两侧试量严格配对。若希望所有系数有理，去掉两因子的相反根号，仍等价于把 \(u_j\) 换成 \(y_j-y_{j+1}\) 后整项除以 \(l\)。
\[
 \begin{split}
 Q_k&=\sum_{j<k}d^j{\cal B}(r_j,u_j),\\
 R_k&=P(y_0)+(d-1)\sum_{j=1}^{k-1}d^{j-1}P(y_j),\qquad
 D_k=d^{k-1}P(y_k),\\
 \sum_{j<k}d^j\langle T r_j,T u_j\rangle&=R_k-D_k .
 \end{split}\tag{ST14}
\]
最后一式逐步用和差乘积。若 \(d=1\)，留下的内部平方恰为零，不能直接用下面的估计。

由收缩、ST12 和平方和，
\[
 \begin{aligned}
 D_k&\le C(1+\beta)(d\rho_l^2)^k N,\\
 \sum_{j<k}d^j\|u_j\|^2&\le {(1+\rho_l)^2\over l(1-d\rho_l^2)}N,\\
 \sum_{j<k}d^jP(r_j)&\le 2l\max(1,(d+1)/(d-1))(R_k+D_k).
 \end{aligned}\tag{ST15}
\]
于是 **对全窗任一方向同时** 有
\[
 \boxed{\quad |Q_k-(R_k-D_k)|
 \le C_{a,b,l,d}\left[\delta_\beta \sqrt{(R_k+D_k)N}
                   +{\beta\over Z_*}N\right] .\quad} \tag{ST16}
\]
证毕只用 ST11 逐项及 Cauchy。取 \(k\) 使 \((d\rho_l^2)^k\le(1+\beta)^{-2}\)，故 \(k=O_{a,b,l,d}(1+\log(1+\beta))\)。由 Young 及 \(R_k\ge P(u)\)，ST12 得
\[
 \boxed{
 Q_k\ge(1-o(1))P(u)-o(N)
  \ge {122\over39}G-o(N).
 }\tag{ST17}
\]
采用 BA6 则右端可改成 \((32g_4+2)G+\|\sum_i(su)_i\|^2-o(N)\)。即使 \(P(u)\) 随裸格增长也无需额外截断。第一步谱窗投影仍是原试验的费用，ST14 之后各步仅需 \((1+lE)^{-1}\) 和有理线性组合。若取 \(d\rho_l^2\le1/2\)，\(k=2\lceil\log_2(1+\beta)\rceil\) 足够。条件不能满足时用 ST16 以前的一般选择。

## 3　精确控制输入总量及必要的读数方向

逐谱值求平方和，写 \(c_\lambda=(1-l\lambda)/(1+l\lambda)\)。除以各谱值的原质量，ST14 测试输入的总平方为
\[
 \sum_{j<k} d^j\lambda(1-c_\lambda^2)c_\lambda^{2j}
 =\lambda\,{1-c_\lambda^2\over1-dc_\lambda^2}
                   (1-(dc_\lambda^2)^k).
 \tag{ST18}
\]
因此可取 \(d=1+\delta_\beta\)，充分细时 \(d\rho_l^2\le(1+\rho_l^2)/2\)。ST16 的第一项系数在此改成 \(O_{a,b,l}(\sqrt{\delta_\beta})\)，由 ST15 原式重算；第二项不变。ST17 仍成立，而
\[
 \sum_{j<k} d^j\|u_j\|^2=(1+o(1))\langle u,E u\rangle,\qquad
 \sum_{j<k} d^j\|r_j\|^2=(1+o(1))\langle u,E^{-1}u\rangle .
\]
这和 N9 测试的两种总平方相同至 \(o(1)\)。N10 的 \(d_{ab}\) 对原嵌套硬窗是最优的。这里得到一来自**不同滤波读数**，没有提高某个原硬窗的界。有限格上也可将 \(d\) 取有理上近似使 \(d-1\asymp\delta_\beta\)。

在正失配支，由 ST4 且 \(0\preceq G_{a,b}\preceq bI\)，取一个公共系数空间 \(D\)，其上 \(G\ge\gamma |z|^2\)，\(\dim D\ge cX\)，并保持 (56)。最终可反驳的命题是
\[
 \#\{\lambda\ge c':\lambda\text{ 为 }\operatorname{sym}
              (Q_k\text{ 在原 }M\text{ 列上的矩阵})\}\ \ge c X .
 \tag{ST19}
\]
每个 \(y_j\) 使用相同 \(z\)，同一序列 \(l,d,k\) 和同一套双锚乘子。这里 \(c,c'>0\) 只取决于固定余量和既有估计。若只要一个方向的数值见证，在该方向用 ST18 除总质量，可找出一步 \(-A_4/\|u_j\|^2\ge(122/39)\gamma/b^2-o(1)\)。选出的步可以依方向而变。ST19 没有给单步的公共秩，也不保证 \(f_z\) 满足 (56) 时每个滤后标量另有同样可见性。特别不能忽略原谱投影成本，或把便宜的 Galerkin 逆替换成 (57) 的精确逆。
