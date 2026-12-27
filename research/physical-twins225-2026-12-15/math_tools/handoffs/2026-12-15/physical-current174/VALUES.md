# 一张只需原有向作用变化的有限表

2026-12-17，JC65–80。沿 [JC5–10](INPUT.md)、[JC46–49](LIFT.md)、[OR25–42](../physical-orbit173/DUAL.md)。这里固定 \(P\)，也可取 \(P=1\)，后一档直接用 [ZR70–76](../physical-zero173/FREQUENCY.md) 及 \(F=I,\ \nu_1=\nu\)。低动量全体共用一张时间网。只在零格动量作滤波扣除，非零格动量由原 Wilson 作用的逐胞有向变化给出。

## 1　端点表及下端

记 \(A(t)=a^P(W)(X_t)\)，\(a(t)=a(W)(X_t)\)。给 \(0<\epsilon\le1\)，令 \(\Pi_\epsilon\) 为 \(\omega_\theta\le\epsilon^2\) 的全部实格动量正交投影，含零模。按
\[
 \lambda(t)=1+|W(X_t)|+|a(t)|+|\widehat A(0,t)|,\quad
 B_0=\int_0^1\lambda\,dt,\quad N=\lceil\epsilon\sqrt m\rceil,\qquad
       \int_{t_{i-1}}^{t_i}\lambda\,dt=B_0/N,\quad d_i=t_i-t_{i-1}
 \tag{JC65}
\]
分为 \(N\) 段。每段给两个原端点 \(U^-=X_{t_{i-1}}, U^+=X_{t_i}\)。对正边起点所属粗胞取任意固定总序。按序把 \(U^-\) 的各胞出边换成 \(U^+\) 的相同出边，令 \(\Delta_{i,x}\) 为第 \(x\) 胞替换后减替换前的 \(Y\)。等价地，每张正向面只读其所遇胞的先后，累加相邻部分替换值之差。正向面最多碰三个胞。于是
\[
 \sum_x\Delta_{i,x}=Y(U^+)-Y(U^-),\qquad
 y_i=\frac1{\sqrt m}\Pi_\epsilon
     \big[\Delta_i-\bar e\,(z(U^+)-z(U^-))\big].
 \tag{JC66}
\]
这里 \(\bar e=\mathbf1/\sqrt M,\ z=(Y-P(H)Y)/\sqrt M\)。所以 \(\widehat y_i(0)=(R(U^+)-R(U^-))/\sqrt{mM}\) 精确成立。局部替换只用于读取函数值，既无条件抽样也不进入 JC3。可取几个次序的任意固定凸组合。

取实 \(b_i\in{\rm ran}\Pi_\epsilon,\ b_0=b_{N+1}=0\)，这里 \(b_i\) 只指对偶格向量。定义
\[
 {\cal R}_\epsilon^P=
  \max_{(b_i)\ne0}
  \frac{\left|\sum_{i=1}^N b_i\cdot y_i\right|}
       {m^{-1/2}\sum_{i=0}^N|b_i-b_{i+1}|+
                       \big(\sum_{i=1}^N d_i|\nabla_{\rm lat} b_i|^2\big)^{1/2}} .
 \tag{JC67}
\]
零模单独取值严格等于网点 \(R(X_{t_i})/\sqrt M\) 极差的一半。记 \(\delta_0=\mathbb P_*\{{\cal R}_\epsilon^P\le D_0\}\)。则
\[
 \boxed{\quad
 1-\Gamma_{m_A}\ge
 \frac{c_P\delta_0\exp[-C_P(D_0^2+1/(\delta_0\epsilon^2))]}
        {1+D_0^2+1/(\delta_0\epsilon^2)}
      - C_P/X-C_Pe^{-c_P V} .
 \quad}                                                           \tag{JC68}
\]
\(\delta_0=0\) 时首项按零。若用 [JC51](LIFT.md) 的信号平方改权则不减 \(C_P/X\)。因此真实损失趋零时，对**每个**固定允许 \(P\)、每个固定 \(\epsilon>0\)，在同一原星号律下 \({\cal R}_\epsilon^P\) 必须依概率趋向无穷。有限多只 \(P\) 的最小值也须如此。判据不用读取 \(\nu_P\)。

对 \(P=1\) 或固定多项式，JC66 的值能仅用原 Wilson 作用值精确取得。一根边绕指定单位方向作左右角 \(h_0,-h_0\) 的左乘，\(0<h_0<\pi\)。因每张相关面线性含该根或其逆，
\[
 D_iY(U)=\frac{Y(e^{h_0 e_i}U)-Y(e^{-h_0 e_i}U)}
                       {2\sqrt\beta\sin h_0} .
 \tag{JC69}
\]
这里 \(e_i\) 表该根上的虚单位方向。故 \(P(x)=1-x/a\) 只另需 \(HY=|f|^2-72V+12Y/\beta\)。固定高次时 \(H^jY\) 是边四元数的有限次多项式，因右不变微分在四元数坐标上系数线性，\(H\) 只由这些导数和 \(f_i\) 组成。沿单根左乘圆可用有限等距三角插值精确求一、二阶导，再按 \(H=-\sum D_i^2+\sum f_iD_i\) 递推。每一步都只增加固定邻域。热流档另需原律上的 \(P_sY\) 和导数，不能当作这么多次局部读数。所有档都还需要 JC5 的单份预解式、确定性流及定网积分。“有限表”指给定轨道后的判别，未断言这些连续对象已由有限精度采样算出。

## 2　为何局部有向差可以代替连续功

记 \(\ell_{i,e}=\int_{t_{i-1}}^{t_i}|W_e(X_t)|dt,\ \ell_i=\int_{t_{i-1}}^{t_i}|W(X_t)|dt\)。对给定面 \(p\) 和该面所属胞 \(x\)，冻结该胞以外的面根在替换时的端点，让此胞的根沿原线走这段，所得有向差就是 \(\Delta_{i,p,x}\)。面在其余根上与原线的球距离至多 \(\sqrt{m/\beta}\,\ell_{i,e}\)。任意异根的缩放混合块范数至多一，给出
\[
 \left|\Delta_{i,p,x}
   -\sqrt m\int_{t_{i-1}}^{t_i}\sum_{e\in p,\ x(e)=x}
                  D_eY_p\cdot W_e\,dt\right|
           \le C m\sum_{e\in p}\ell_{i,e}^2 .
 \tag{JC70}
\]
同面各胞的有符号误差之和正好等于零。以面起点所在胞为根，将误差沿面所遇胞之间的邻边搬回。每面至多常数条边，每条粗边只遇固定多个正面，包括绕环边。于是有逐段确定性的
\[
 \Delta_i-\sqrt m\int_{t_{i-1}}^{t_i}a(t)\,dt
       =\nabla_{\rm lat}^* F_i,\qquad |F_i|\le C m\,\ell_i^2.
 \tag{JC71}
\]
范数可直接由 \(\sum_e\ell_{i,e}^2\le\ell_i^2\) 得到。因而用原 \(d_i\) 收费，
\[
 \sum_i d_i\left|\frac{F_i}{\sqrt m\,d_i}\right|^2
   \le C m \max_i\ell_i^2\sum_i\frac{\ell_i^2}{d_i}
   \le C B_0^2/\epsilon^2 .
 \tag{JC72}
\]
末式用 JC6 和 \(\ell_i\le B_0/N\)。这一步既不控制 \(\sum |F_i|\) 也不接触单面的原力二阶矩。

另一种看似相近的表只记录每个起点归胞的 \(Y_x=\sum_{x(p)=x}Y_p\) 的两端差。此时误差一般是一阶，按同面搬运直接得到的上端是
\[
 \int_0^1\sum_{p,e\in p}\beta|\operatorname{Im}P_p(X_t)|^2
                                    |W_e(X_t)|^2\,dt .
 \tag{JC73}
\]
该项若有星号平均一致上端，也可用这种简单归胞。JC9 只给合力的乘法估计，逐面尾和 \(\int |W|^2\le2\) 不能直接相乘。JC70 借助有向混合端点取消所有这类一阶项。它说明在原律已知界内，哪些“局部作用变化”足以支撑结论。

## 3　原时间上的两边比较

令 \(r_\infty^P\) 是在 JC46 中允许任意实中心时
\(\max(\|p\|_\infty,\|J\|_{L^2(dt)})\) 的下确界。写
\[
 T_\gamma=\int_0^1\left[
   \nu_P(X_t)+|a(t)|^2+\mathscr G(a(t)-A(t))\right]dt,\qquad
 E_*T_\gamma\le C_P,\qquad B_0^2\le C T_\gamma .
 \tag{JC74}
\]
用 JC6、7、9、29、49 得到。把 \(y_i\) 改成 \(\int_{t_{i-1}}^{t_i}\Pi_\epsilon A(t)dt\) 得到的商记 \(\mathcal R'\)。JC66 恰好扣去 \(a-A\) 的零模。非零模按 JC71–72 及 \(K_*(a-A)\) 的段均值，用原时间 Jensen 得
\[
             |{\cal R}_\epsilon^P-\mathcal R'|
                              \le C\sqrt{T_\gamma}/\epsilon .
 \tag{JC75}
\]
确实两组输入之差可写为 \(d_i\Pi_\epsilon\nabla_{\rm lat}^*J'_i\)，
\(\sum d_i|J'_i|^2\le C T_\gamma/\epsilon^2\)，同一试验先作分部再 Cauchy 即可。

对任意投影带内段数据 \(y_i'\)，JC67 的商精确等于
\[
 \min\ \max\!\left(\max_{0\le i\le N}|p_i|,
                              (\sum_i d_i|J_i|^2)^{1/2}\right),
 \qquad
       y_i'=\frac{p_i-p_{i-1}}{\sqrt m}+d_i\nabla_{\rm lat}^*J_i .
 \tag{JC76}
\]
可只用带内量。此线性约束满射，\(J_i=0\) 也可递推。最大范数单位球的像是含零为内点的紧对称凸体。用 \(d_i\) 作流内积，伴随在两个槽上分别为 \((b_i-b_{i+1})/\sqrt m\) 和 \(\nabla b_i\)，故支撑函数为 JC67 的分母，两端跳都计。有限维分离给 JC76。零模只剩同时平移所有 \(p_i\) 的自由度，故得极差一半。也可用 [OR41–42](../physical-orbit173/DUAL.md) 的同一组正权三对角逆复核。

取 \(y_i'=\int\Pi_\epsilon A\)，任意原线可行 \(p,J\) 的端点及段均值给出 \(\mathcal R'\le r_\infty^P\)。反向用 JC76 极小值，带外取 \(J=K_*(1-\Pi_\epsilon)A\)，二范至多 \(\sqrt{T_\gamma}/\epsilon\)。带内取每段 \(J_i\)，端点 \(p_i\) 线性插值另加
\[
 \sqrt m\left(\int_{t_{i-1}}^t\Pi_\epsilon A(w)\,dw
                      -\frac{t-t_{i-1}}{d_i}y'_i\right).
 \tag{JC77}
\]
为控制这项，JC65 的钟可直接**另加** \(|A|\)，或保持 JC65 原样并作如下修正。令 \(\widetilde A=a-\bar e\,\widehat{(a-A)}(0)\)。则 \(|\widetilde A|\le |a|+|\widehat A(0)|\)，且 \(A-\widetilde A\) 零和、可由 \(K_*(A-a)\) 的邻流支付。先用 JC75 的同一估计把 \(\mathcal R'\) 换成 \(\widetilde A\) 的商。再对 \(\widetilde A\) 施 JC76–77，修正项至多 \(2\sqrt m B_0/N\)。最后在流上补回 \(K_*(A-a)\)，保持 \(p\) 不变。于是按原 JC65 有
\[
 \boxed{\qquad
      |r_\infty^P-{\cal R}_\epsilon^P|
                                  \le C\sqrt{T_\gamma}/\epsilon .
 \qquad}                                                          \tag{JC78}
\]
特别不必给每段的 \(\int |A-a|\) 指定上端。对偶表的误差界覆盖整个频带的相干试验。

**完全预定的网，不读任何段内量。** 若只给原轨道的等时端点，可直接取 \(N=\lceil\epsilon^2 m\rceil,\ t_i=i/N\)，略去 JC65 的 \(\lambda,B_0\)。JC68、78、80 保持不变。事实上 \(m\max_i\ell_i^2\le(m/N)\int_0^1|W|^2\le2/\epsilon^2\)，JC72 的右端可换成 \(C/\epsilon^2\)。JC77 的修正项二范上确界直接以 \(2\sqrt{m/N}(\int |A|^2)^{1/2}\le 2\sqrt{T_\gamma}/\epsilon\) 支付。这一档的表只需给定端点处的原作用值和有向替换值，多项式滤波另用 JC69 的有限旋转。它把选网工作换成了较多端点。

若要保留 \(O(\sqrt m)\) 个主网点，JC65 的积分也可由轨道值的细分极限恢复。固定格和 \(m\) 后在任何子段取网径趋零的细分。JC71 给 \(\sum_i|\Delta_i-\sqrt m\int_i a|\le C m\max_i\ell_i\sum_i\ell_i\to0\)，故 \(\sum_i|\Delta_i|/\sqrt m\to\int|a|\)。同理 \(R/\sqrt M\) 的变差除 \(\sqrt m\) 给 \(\int|\widehat A(0)|\)，原场乘积球弧长乘 \(\sqrt{\beta/m}\) 给 \(\int|W|\)。这里恢复弧长仍需要整条原轨道，不能以有限个粗网端点代替细分极限。

把中心改成离 \(\int_0^1 R(X_t)dt/\sqrt M\) 最近的允许整数。由 JC14、22，在 \(Y\le A_0 V,\ |z|\le\sqrt M\) 上 \(|R|/M\le256 A_0+1\)，其中 \(A_0\) 只用 JC22 选取，坏集概率至多 \(C_P e^{-c_P V}\)。在坏集上由 JC15 仍有 \(|R|/M\le C_P(1+\beta)\)。用 JC6–7 和 Markov，坏集给 \(\int_0^1 |R(X_t)|dt/M\) 的贡献超过一的星号概率至多 \(C'_P e^{-c'_P V}\)。取统一 \(A_*=256 A_0+4\) 后，除上述例外外，平均落在 \([-A_*\sqrt M+1,A_*\sqrt M-1]\) 内。此时调整仅把 \(p\) 的零模减去时间均值再加绝对值至多 \(1/2\) 的常数。故
\[
 C_P(\gamma)\le C(1+({\cal R}_\epsilon^P)^2+T_\gamma/\epsilon^2)
                 \exp\{C[({\cal R}_\epsilon^P)^2+T_\gamma/\epsilon^2]\}.
 \tag{JC79}
\]
在 JC68 的事件中再删 \(T_\gamma>4C_P/\delta_0\) 的部分。若中心例外超过 \(\delta_0/4\)，则 \(\delta_0\le C e^{-cV}\) 时结论平凡。否则剩下至少 \(\delta_0/2\)。用 JC48 即得 JC68。若想只用无条件平均，则由星号密度上端和 Markov，
\[
 1-\Gamma_m\ge
 \frac{c_P\,e^{-C_P(\epsilon^{-2}+E_{\sigma,U}({\cal R}_\epsilon^P)^2)}}
           {1+\epsilon^{-2}+E_{\sigma,U}({\cal R}_\epsilon^P)^2}
             -C_P/X-C_P e^{-c_P V}.
 \tag{JC80}
\]
这张表不带任何实际双份测量，若均方受极少数曲线影响可保留 JC68。
