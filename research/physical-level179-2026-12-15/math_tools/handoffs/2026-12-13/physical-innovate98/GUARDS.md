# 在长弧两头各留一张片

本页给两个新判据。第一个只量四片上两个外端在给定内端后的相关。第二个是可选的归一改进，只用一个单边函数拟合问题。它们不要求逐点对数核有指定符号。原 Wilson 细化上所需的四片上端仍未证明。

## 1　同一热圆的四个坐标

沿用 [OVERLAP](OVERLAP.md) 的相、低窗、原格及真实读数。按 [BRIDGE (1)](../physical-block97/BRIDGE.md) 用 \(U_s\) 记正步核，\(\operatorname{Tr}U_R=1,\ \|U_s\|_{\rm op}\le1\)。置 \(\rho(x)=U_R(x,x)\)，
\[
 T_s(x,y)=\log\frac{U_s(x,y)}{\sqrt{\rho(x)\rho(y)}},\qquad
 P_s(x,y)=U_s(x,y)U_{R-s}(x,y).
\]
所有密度都对原片底。真两带 \(\mathcal A,\mathcal B\) 的宽度 \(h\) 取足够大的固定整数。令
\[
 A=X_0,\quad B=X_b,\quad A'=X_{-h},\quad B'=X_{b+h},
 \qquad U=X_{-\ell},\quad V=X_{b+\ell},\qquad
 \ell=b+h,\quad t=R-b-2\ell .
\]
下标 \(X_s\) 是完整空间片，单独的 \(X,Y\) 仍是带内读数向量。\(t>0\) 在充分大盒自动成立。长补弧上给 \(A=x,B=y\) 后，\(U=u,V=v\) 的真条件密度是
\[
 p_{xy}(u,v)=\frac{U_\ell(x,u)U_t(u,v)U_\ell(v,y)}{U_{R-b}(x,y)} .
\]
记 \(p^1_{xy},p^2_{xy}\) 为两边缘。给四片后，两条外带由分开的真桥生长。左侧只用 \(x,u\)，右侧只用 \(y,v\)。有
\[
 D(x,y,u,v)=\log\frac{p_{xy}}{p^1_{xy}p^2_{xy}}
       =\log\frac{U_t(u,v)U_{R-b}(x,y)}
                 {U_{t+\ell}(x,v)U_{t+\ell}(u,y)} .                \tag{G1}
\]
这里的 \(D\) 是标量，区别于 [OVERLAP](OVERLAP.md) 的共同次概率。

给任意候选 \(Q^0(J,A,B)\)，记
\[
 \epsilon={\rm TV}(Q^0_{AB},P_b),\quad H=I_{Q^0}(J:A,B),\quad
 d=I_{Q^0}(A:B\mid J),\qquad
 \pi=Q^0_J Q^0_{A|J}Q^0_{B|J}.
\]
用该候选的条件边缘乘积计算
\[
 \boxed{\quad \zeta=\int \chi^2(p_{xy}\Vert p^1_{xy}p^2_{xy})\,
                                              d\pi_{AB}(x,y) .\quad} \tag{G2}
\]
精确生成且 \(d=0\) 时，底就是 \(P_b\)。若 \(d=0,\ \epsilon>0\)，也要用试律底。仅当已知 \(\pi_{AB}\le cP_b\) 或另有尾部估计，才可相应改用真底。固定有限 Wilson 格的连续核严格正，(G2) 有限，未主张跨格有共同界。

## 2　一次相乘消去分母

从 \(Q^0,\pi\) 分别按 \(p_{xy}\) 和两条真桥扩展，所得律记为 \(\bar Q,W_0\)。先从真实两带和外端的联合律 \(P\) 按 \(Q^0(J\mid A,B)\) 补标签，得 \(P^+\)，在试律空集上任取后验。则
\[
 {\rm TV}(P^+,\bar Q)=\epsilon,\qquad
 {\rm KL}(\bar Q\Vert W_0)=d .
\]
在 \(W_0\) 上乘 \(e^D\)，归一为 \(W\)。事实上
\[
 p_{xy}(u,v)e^{D(x,y,u,v)}=
  \frac{U_\ell(x,u)}{U_{t+\ell}(x,v)}
  \frac{U_\ell(v,y)}{U_{t+\ell}(u,y)}
                      U_t(u,v)^2 .                                \tag{G3}
\]
故给 \(L=(J,U,V)\) 后，**在 \(W\) 下**两栏独立。分母 \(U_{R-b}(x,y)\) 已精确消去。另一方面
\[
 E_{W_0}e^D=1+\zeta,\qquad E_{W_0}e^{-D}=E_{P^+}e^{-D}=1,\qquad
 \chi^2(W_0\Vert W)=\zeta .
\]
最后一式的顺序很重要。因而 \({\rm TV}(W_0,W)\le\sqrt\zeta/2\)。这一步没有估计完整补带相对于两个独立生长核的散度。

## 3　外端共享信息只用三次原两片输入

先取任意次概率 \(F\le P^+,\bar Q\)，并使 \(F_{A'U},F_{B'V}\le Q^0_{AB}\)。两次使用同一个候选时只需投影坐标顺序与下标相同。令 \(m=F(1)=1-\eta>1/2,\ Q=F/m\)。则
\[
 I_Q(L:\mathcal A,\mathcal B)
       \le C\{H+d+h_2(\eta)\}.                                   \tag{G4}
\]
证明中所有事件都允许依赖整条带。首先有
\[
 I_Q(J:\mathcal A,\mathcal B\mid U,V)
 \le I_Q(J:\mathcal A,\mathcal B,U,V)
 \le (H+h_2(\eta))/m .
\]
第二步用 \(\bar Q\) 的接受位，因为该律给 \(A,B\) 后，新增部分不再读 \(J\)。

真外端联合边缘为 \(P_t\)。给两带后的 \(U,V\) 密度相对该边缘的对数为
\[
 L_* = T_b(A',U)+T_b(B',V)
                -T_{R-t}(U,V)-T_{R-b-2h}(A',B') .
\]
这是先消去 \(U_t(U,V)\) 再写成 \(T_s\) 的结果。取参考 \(P_{\mathcal A,\mathcal B}\otimes P_t\)，即得
\(I_Q(U,V:\mathcal A,\mathcal B)\le\log(1/m)+E_Q L_*\)。
对真实任意一对时间片有 \(E_{P_s}e^{-T_s}\le1\)，由
\(\langle\sqrt\rho,U_{R-s}\sqrt\rho\rangle\le1\)。每个负号项按熵变分在 \(Q\) 下至多 \(\log(1/m)\)。
对 \(T_b(A',U)\) 先写成 \(\log[P_b/(\rho\otimes\rho)]-T_{R-b}\)。前一项的期望为
\[
 I_Q(A':U)+{\rm KL}(Q_{A'}\Vert\rho)+{\rm KL}(Q_U\Vert\rho)
                       -{\rm KL}(Q_{A'U}\Vert P_b) .
\]
各单端散度至多 \(\log(1/m)\)，且
\(I_Q(A':U)\le(H+d+h_2(\eta))/m\)，因为 \(F_{A'U}\le Q^0_{AB}\)，试律的两栏互信息至多 \(H+d\)。对 \(B',V\) 相同。合并得 (G4)。这里保留了两张外端与**两条完整带**的信息。

取 \(F=P^+\wedge\bar Q\) 后，再逐次在 \(A',U\) 和 \(B',V\) 的边缘稀释到与 \(Q^0_{AB}\) 的交，每次损失至多 \(\epsilon\)。若加取与 \(W\) 的交，这几步总损失仍至多
\[
                   a=3\epsilon+\sqrt{d/2}+\sqrt\zeta/2 .            \tag{G5}
\]
这是因为 \(\bar Q,W\) 的总变差至多后两项。对共同次概率的每次稀释只会减少其余投影。对给定 \(h\)，上述构造不使用原长弧的任何解析延拓。

## 4　两种谱窗比较

**小误差。** 用 (G5) 得到的 \(F\) 并忘去无关坐标，直接使用 (G4) 与 [OVERLAP (O2)](OVERLAP.md)，在 \(a\le\eta_*\) 时
\[
 M e^{-\gamma b}\le C_\gamma
   \{1+H+d+\sqrt{K_R M}\,a\sqrt{\log(e/a)}\}.                       \tag{G6}
\]
尤其当 \(H\le R^{\alpha+o(1)}\)，\(a\to0\) 且 \(a\le R^{-\beta+o(1)}\) 时，
\(0\le\alpha<3,\ \beta\ge0\)，
\[
        \boxed{\quad\Delta_\xi\ge C^{-1}\min\{3-\alpha,3/2+\beta\}.\quad} \tag{G7}
\]
若用实际 \({\rm TV}(W_0,W)\) 替代 \(\sqrt\zeta/2\)，仍成立。特别它可能远小于该二阶矩上端。

**允许剩余相关增长。** 假设某指定支撑相在 \((0,g)\) 有谱且 \(Cg\le3/2\)，取 [WINDOW (W4)](../physical-thick97/WINDOW.md) 的事件 \(E=\{X\cdot Y>Me^{-\gamma b}/4\}\)，\(P(E)>p>0\)。令 \(\epsilon\le p/6\)。不与 \(W\) 取交，改将前述 \(F\) 限到 \(E\)，则 \(m\ge p/2\)。上面的 (G4) 证明只需把常数改成 \(C_p\)。由 \(F\le\bar Q\)，按接受位拆开相对熵，得
\[
 \begin{split}
 {\rm KL}(Q\Vert W_0)&\le (d+h_2(1-m))/m,\\
 I_Q(X:Y\mid L)&\le {\rm KL}(Q\Vert W)
  \le (d+h_2(1-m))/m+\log(1/m)+\log(1+\zeta).
 \end{split}
\]
第一行在 \(\bar Q\) 上把事件接受位与全部数据一起读，额外信息至多该位熵。第二行用 \(E_{P^+}e^{-D}=1\) 和 \(F\le P^+\)。代入 [REFINE (5)](../physical-positive97/REFINE.md)，得
\[
  M e^{-\gamma b}\le C_p\{1+H+d+\sqrt{M(1+d+\log(1+\zeta))}\}.
                                                                    \tag{G8}
\]
故 \(\epsilon\to0,\ H\le R^{\alpha+o(1)},\ d+\log(1+\zeta)\le R^{\delta+o(1)}\)，
\(0\le\alpha,\delta<3\) 时
\[
        \boxed{\quad \Delta_\xi\ge C^{-1}
                     \min\{3-\alpha,(3-\delta)/2\}.\quad}           \tag{G9}
\]
相对于 [TIPS (13)](../physical-positive97/TIPS.md)，原先独立的 \((4-\alpha)/2\) 限制在这里由四片测试代替。若 \(\delta<\alpha-1\)，它对剩余相关的要求比分别给整条补带付 \(H/R\) 更适合该区间。不过 (G2) 需要另证，不能把 (G9) 当作只由 \(H,d,\epsilon\) 得出的结论。

两种结论都在同一原场提取上逐相比较。先固定违反下端的相、开窗及其宽度 \(h\)，再用任意大盒、每盒任意深细化上的相应上端即可。可预先要求任意大的固定 \(h\) 都通过。若只对某个试定 \(h\) 通过，必须另证该宽度足以读到所选低窗。

## 5　可改动的单端因子

把 (G1) 的 \(D\) 换成任意有限可测
\[
 r=\log U_{R-b}(x,y)-f(j,x,u,v)-g(j,y,u,v).
\]
要求 \(Z_r=E_{W_0}e^r\) 有限且非零。此时 \(W=e^rW_0/Z_r\) 仍条件独立。(G5) 最后一项可用
\[
 \frac12 E_{W_0}|e^r/Z_r-1|
      \ \le\ \frac12\sqrt{Z_r E_{W_0}e^{-r}-1} .                   \tag{G10}
\]
(G8) 中的 \(\log(1+\zeta)\) 则可用
\[
          \big[\log Z_r+\log E_{P^+}e^{-r}\big]_+ .                \tag{G11}
\]
两处负指数的底有区别。要避免在真律的试后验空集上定义 \(r\)，可只在 \(F\) 上用相应负指数积分。还可先加新的、分别从本端及 \(L\) 抽出的标记，只要另付它们在 \(Q\) 下与带的信息费用。用 \(r=D\) 则两种负指数的平均均严格为一。

对于 \(\epsilon=d=0\) 另有一个完全以真热圆写成的量。记
\[
 \mathcal F=\inf_{f(x,u,v),g(y,u,v)}
   \left[\log E_P e^{r}-E_P r\right],\qquad
 r=\log U_{R-b}(x,y)-f(x,u,v)-g(y,u,v).                           \tag{G12}
\]
只需有界的两种函数即可。此时不用取交、抽事件或投影预测，直接在真律上补原标记，按 (G4) 与 \({\rm KL}(P^+\Vert W)\) 得
\[
          c_0M e^{-g_0 b}\le C_0\{H+\sqrt{M\mathcal F}\}.           \tag{G13}
\]
若 \(d>0,\epsilon=0\)，将 (G12) 的正指数底改成 \(W_0\)，负的一阶项仍在 \(P^+\) 下。(G13) 中 \(H\) 改成 \(H+d\)，\(\mathcal F\) 改成 \(d+\inf[\log E_{W_0}e^r-E_{P^+}r]\)。括号整体非负，因为它正是相对熵的下确界。

给定 \(u,v\) 时 \(P(dx\,dy\mid u,v)\) 是短桥，密度
\[
          \frac{U_\ell(u,x)U_b(x,y)U_\ell(y,v)}{U_{b+2\ell}(u,v)} .
\]
因此 (G12) 可在各短桥上分开拟合，再用只依 \(u,v\) 的加数逐桥归一。有限字母时还有对偶式
\[
 \mathcal F=\max_{\Gamma_{AUV}=P_{AUV},\ \Gamma_{BUV}=P_{BUV}}
 \left[\int\log U_{R-b}(A,B)\,d(\Gamma-P)-{\rm KL}(\Gamma\Vert P)\right]. \tag{G14}
\]
确实由熵变分与边缘条件先得右边不大于左边。右边在紧多面体上取到最大，严格正的可行点 \(P\) 使最优点也严格正，否则朝 \(P\) 走一小步的熵增含 \(-s\log s\)。在全部保边缘方向上取导，\(\log(\Gamma/P)-\log U_{R-b}\) 正交于同时具有零行、零列和的扰动，逐个 \(u,v\) 由四格扰动知它是两单端函数之和。代回即取等。原连续格可用 (G12) 作为定义和上端，不需要假定无限维的对偶可达。

\(\mathcal F\) 只衡量真短桥上保住两侧边缘后，长弧的对数核能带来多少净增加。它至多 \(\log(1+\zeta)-E_P D\)，因为可选 \(r=D\)，这时 \(E_P D=I_P(U:V\mid A,B)\ge0\)。若 \(H\le R^{\alpha+o(1)}\) 且 \(\mathcal F\le R^{\delta+o(1)}\)，(G13) 对负的 \(\delta\) 也给 (G9) 的表达式，无需 \(3/2\) 截断。这里的 \(\epsilon=d=0\) 是严格条件。
