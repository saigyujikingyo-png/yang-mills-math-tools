# 等长方向的同步中心路

沿用 [GEODESIC](GEODESIC.md)。令 \(I\) 是 \(z\ne1\) 的非单位轴集，\(k=|I|\)，假定 \(L_i=a\) 对所有 \(i\in I\)。其他边长可以不同。取任意最短对数 \(a_v\in\mathfrak t\)，\(\exp a_v=v\)，写
\[
        J_v=a_v/(2\pi),\qquad
        q_v=C_{\rm ad}|J_v|^2=\#\{\alpha:\alpha(J_v)\ne0\}.
\]
每个非零根值都是 \(\pm1\)，见 [ORBITS (R1)](../small-bridge79/ORBITS.md)。定义一份复色的同步势
\[
       \Phi_I(\theta)=\sum_p
          \left[\Omega\big(p+(\theta/a)\mathbf 1_I\big)-\Omega(p)\right].
\]
取正负两份根的重数已在 \(q_v\) 中。对 \(k=1\) 正是 [第 76 轮 AXIS (1)](../spatial-flux76/AXIS.md) 的单轴 \(\Phi_i\)。

若有同一个非单位 \(v\in Z(G)\) 满足 \(z_i=v^{\varepsilon_i},\ \varepsilon_i=\pm1\) 于每一活跃轴，则
\[
 \boxed{\begin{split}
       S(z)&=\frac{\sqrt{k}\,q_v\sqrt V}{a\sqrt{C_{\rm ad}}}
                          \int_0^{2\pi}\sqrt{2\Phi_I(\theta)}\,d\theta,\\
       T_z&=\frac{\sqrt{kV}}{a\sqrt{C_{\rm ad}}}
                          \int_0^{2\pi}\frac{d\theta}{\sqrt{2\Phi_I(\theta)}}.
 \end{split}}                                                       \tag{K11}
\]
一条取到最小值的路为 \(x_i=\varepsilon_i J_v\theta\)，\(0\le\theta\le2\pi\)，其余坐标为零。第二式是这条路的零能时长。所有带符号选择都用同一个基本余权方向。对于非单连通群，即使同一 \(v\) 有几个等长最短提升，也可先选一个，令反向轴用其负向。所有最小路的等号分类见 [REARRANGE](REARRANGE.md)。

## 1　算术平均给下端

可以固定未使用轴在零。令 \(r_i(\theta)=F_i(r,\theta)/F_i(r,0)\)，其中热时间 \(r>0\) 暂固定。取一根 \(\alpha\) 并写 \(\theta_i=\alpha(x_i)\)。由 (K2)，这个根的积分只用
\[
       1-\prod_{i\in I}r_i(\theta_i)
         \ \ge\ \frac1k\sum_{i\in I}\big(1-r_i(\theta_i)^k\big).
\]
这是非负数 \(r_i(\theta_i)^k\) 的算术平均与几何平均比较。因长度相同，每一项的积分用相同的 \(\Phi_I\)。令 \(U_I(x_i)=\sum_\alpha\Phi_I(\alpha(x_i))\)。故
\[
       W(x)\ge k^{-1}\sum_{i\in I}U_I(x_i),\qquad
       \sqrt{2W(x)}\,|\dot x|_L
         \ge \frac{\sqrt V}{a\sqrt k}
             \sum_{i\in I}\sqrt{2U_I(x_i)}\,|\dot x_i|.
\]
每个单轴沿实提升积分。用
\(C_{\rm ad}|\dot x_i|^2=\sum_\alpha\alpha(\dot x_i)^2\)
作第二次 Cauchy，得
\[
  \int\sqrt{2U_I(x_i)}|\dot x_i|
   \ge \frac1{\sqrt{C_{\rm ad}}}
       \sum_\alpha |n_{\alpha i}|
                  \int_0^{2\pi}\sqrt{2\Phi_I(\theta)}\,d\theta ,
 \qquad n_{\alpha i}=\alpha(x_i({\rm end}))/(2\pi)\in\mathbb Z .
\]
初点提升为零。按 [AXIS (6) 的余根减法](../spatial-flux76/AXIS.md)，
\(\sum_\alpha |n_{\alpha i}|\ge q_{z_i}\)。因此对任意同长轴标号，即使不满足 (K11) 的同一中心元条件，仍有
\[
        S(z)\ge\frac{\sqrt V\sum_{i\in I}q_{z_i}}
                           {a\sqrt{k C_{\rm ad}}}
                      \int_0^{2\pi}\sqrt{2\Phi_I(\theta)}\,d\theta .
\]

## 2　取等并核时长

在上述同步路上，每根只见全零或者每个活跃坐标均为 \(\pm\theta\)。每个 \(F_i\) 是相角的偶函数，所以 \(W=q_v\Phi_I\)。全表线元为
\(\sqrt{kVq_v}\,d\theta/(a\sqrt{C_{\rm ad}})\)。故加权长度正好达到下端，零能定时即为 (K11)。时间积分有限，因为 \(\Phi_i(\theta)\le\Phi_I(\theta)\le k\Phi_i(\theta)\)，零横模给
\(\Phi_i(\theta)\ge c|\theta|_{2\pi}/a\)。这也核对了 \(q_v\) 在作用中出现一次、在时长中完全消去。

当 \(k\ge2\) 且 \(\theta\notin2\pi\mathbb Z\)，有 \(\Phi_i(\theta)<\Phi_I(\theta)<k\Phi_i(\theta)\)，因为 \(0<r_i(\theta)<1\) 且 \(1-r_i(\theta)^k=(1-r_i)(1+\cdots+r_i^{k-1})\)。故在这种同步情形也可直接从积分看出
\(\sqrt k\,S_i(v)<S(z)<kS_i(v)\)。

