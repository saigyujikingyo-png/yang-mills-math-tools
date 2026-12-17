# 把紧邻两端的快变化降权

JX104–112。读取同一单份原扩散的若干终止时长，不增加原式 (29) 的次数。这里给 [JX30](LIFT.md)、[JX83](SCALAR.md) 的强形式，单独抑制只在极短时段有用的预测变化。以下 \(v_0\le v\le m=m_A,\ v_0\ge2\)。

## 1　先对标准差积分

记 [JX10](BRIDGE.md) 中时长 \(v\) 的非负被积量为
\[
 b_{l,v}(t,U)=\sum_j\alpha_{j,l,v-t}(U)
        \operatorname{Var}^{\sigma}_U(P_{t-\sigma}H_{j,l}),\qquad
 \bar B_{l,v}(U)=\frac1v
             \left(\int_s^{v-s}\sqrt{b_{l,v}(t,U)}\,dt\right)^2 .
 \tag{JX104}
\]
由 Cauchy 有 \(\bar B_{l,v}\le B_{l,v}\)。将 JX10 的 \(B_l\) 改为 \(\bar B_{l,v}\) 所得的测度记作 \(\bar\nu_v\)，相应指数积分写 \(\bar{\mathcal I}_A(v)\)。则
\[
 \boxed{\begin{split}
 1-\Gamma_m&\ge
 \frac{c[S_D(m)-C/\sqrt X]_+^2}
 {(1+\epsilon^{-2})(1+\bar{\mathcal I}_A(m))+\mathcal P_{A,\epsilon}}
                       -Ce^{-cV},\\
 \frac{S_D(v)^2}{1+\bar{\mathcal I}_A(v)}&\le
     C\left[X^{-1}+\left(1+\frac{vL^2}{m\beta^{3/2}}\right)(1-\Gamma_m)
                   +e^{-cV/\beta^{25}}\right].
 \end{split}}
 \tag{JX105}
\]
证明无需新的末字。JX13 中每个时刻的被积张量由 JX14–15 逐场上控为 \(C\sqrt{b_{l,v}}\)，在时间上只用三角不等式便得 \(\sum_{k\le d}|D^k W_l|^2\le C\bar B_{l,v}\)。同理 JX22 最后的被积误差上端为 \(C_P\beta^{3/2}a\sqrt{b_{l,v}}\)，故可按相同方式改进。JX39–44、87–89 只需这两处以及 \(\bar B_{l,v}\le4v\)。因 \(\bar\nu_v\le\nu_v\)，[JX102](EXCURSIONS.md) 的结论照用，阈值还可选得 \(e^{B b_L^2}\bar\nu_v([b_L,\infty))\to\infty\)。

## 2　只同测量时长相配的谱带能有效贡献无权质量

令 \(\mathcal E_H\) 为 \(H\) 的谱分解，取有限正测度
\[
 \pi(dx)=\sum_l\left(
       \langle u_l,\mathcal E_H(dx)u_l\rangle+
       \langle v_l,\mathcal E_H(dx)v_l\rangle\right),
 \qquad \pi([0,\infty))\le2n_D .
 \tag{JX106}
\]
\(v_l=u_l h\) 是端窗号列，非时长。对每个固定 \(0<\gamma<1\)，有
\[
 \sum_l E_\rho\bar B_{l,v}
     \le C_\gamma\sigma
          \int\min\{vx,(vx)^{-\gamma}\}\,\pi(dx)
 \tag{JX107}
\]
零端记零。事实上令
\[
 f_l(t,U)=\mathbf1_{t\ge s}
       \sum_{g=u_l,v_l}\operatorname{Var}_U^\sigma(P_{t-\sigma}g)
 \tag{JX108}
\]
（指示为零时不计算负时长）。则 \(b_{l,v}\le2 f_l\)。在 JX104 按 \((t/v)^\gamma\) 做时间 Cauchy，得
\[
 \bar B_{l,v}\le\frac{2}{1-\gamma}
                     \int_0^v (t/v)^\gamma f_l(t,U)\,dt .
 \tag{JX109}
\]
对 \(t\ge s=2\sigma\)，\(E_\rho f_l\) 的对应谱乘子为
\(e^{-2(t-\sigma)x}(1-e^{-2\sigma x})\le2\sigma x e^{-tx}\)。在 \(vx\le1\) 直接积分，\(vx>1\) 换元 \(u=tx\) 并延到无穷得 JX107。故若有谱质量但其大部只在 \(vx\) 的两端逃逸，无权质量反而趋零。这条谱上端没有穿过 JX105 的指数权。

## 3　在同一条真实路径上检查整组时长

对一条长度为 \(m\) 的真路径，令 \(M^g_a=E[g(U_m)\mid\mathcal F_a]\)，其中 \(g=u_l,v_l\)。置
\[
 \begin{split}
 \mathcal Q_A
 &=\sum_l E_\rho \mathbf1_\Omega e^{A(r-l)^2}
                  \int_0^m f_l(t,U)\,dt\\
 &=E\sum_l\int_0^{m-s}
       \mathbf1_\Omega(U_a)e^{A(r(U_a)-l)^2}
       \sum_{g=u_l,v_l}|M^g_{a+\sigma}-M^g_a|^2\, da.
 \end{split}
 \tag{JX110}
\]
等式由 \(a=m-t\) 的条件方差。它使用公用的末端，第一次读号之前的预测也包含在内。由 JX12 有 \(\mathcal Q_0\le2\sigma n_D\)。取 \(\gamma=1/2\) 后 JX109 积分换序给
\[
 \int_{v_0}^m\bar{\mathcal I}_A(v)\frac{dv}{v}\le8\mathcal Q_A,\qquad
 \sum_{j:\ v_0\le2^j\le m}\bar{\mathcal I}_A(2^j)
                         \le\frac4{1-2^{-1/2}}\,\mathcal Q_A .
 \tag{JX111}
\]
确实对每个 \(t\) 只须积 \(\int_t^\infty(t/v)^{1/2}dv/v=2\)，离散对应几何级数。没有另付 \(\log m\) 次短时预测费用。

写 \(D(v)=X^{-1}+(1+v L^2/(m\beta^{3/2}))(1-\Gamma_m)+e^{-cV/\beta^{25}}\)，可取 JX105 中同一固定 \(C\)，则
\[
 \boxed{\quad
  \int_{v_0}^m
       \left[\frac{S_D(v)^2}{C D(v)}-1\right]_+ \frac{dv}{v}
                       \le 8\mathcal Q_A .
 \quad}
 \tag{JX112}
\]
二进时长的和同理。若 \([v_1,v_2]\subset[v_0,m]\) 上 \(S_D(v)\ge c_0>0\) 且 \(D(v_2)\to0\)，则 \(\mathcal Q_A\gtrsim \log(v_2/v_1)/D(v_2)\)。仅有 JX2 并不能保证存在这样一段。同样不能仅凭 JX107 推出指数矩小。JX112 的用处是允许在一条有公共末端的真路径上考查多个辅助时长，给真正的多时长反向要求。
