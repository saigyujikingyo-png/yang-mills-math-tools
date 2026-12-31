# 不分压强差，远离热指数上界的正筛选在所有高频指数小

沿 [Angle](Angle.md) 的同史前件，仍取 \(Y=tT,\ 1\le t\le M\)，在同一截面删去 [Angle §6](Angle.md) 规定的真实平台，余根为 \(\mathcal R\)。写
\[
       W_i=\mu_i(Y)/Y-a\le0,\qquad m_i=e^{Y W_i}.
\]
这个上界用 \(A(Y)/Y\le a\)。\(aY\) 是由单位短边给出的上界，未必等于真实谱顶 \(A(Y)\)。

给定固定 \(\epsilon,d>0\) 和充分大的 \(D>d\)，有显式非负函数 \(f_Y\le1\)，支撑在 \([-2D,-d/2]\)，在 \([-D,-d]\) 上 \(1-f_Y\le e^{-cY}\)，使
\[
  \boxed{\quad
  \sup_{\substack{Y\operatorname{dist}(\theta,\mathbb Z)\ge1+\epsilon\\
                   |u|\le u_0}}
      \left|\sum_{i\in\mathcal R}m_i f_Y(W_i)
                    e^{iu\mu_i(Y)+2\pi i k_i\theta}\right|
                \le C e^{-cY},\qquad u_0>0 .\quad}               \tag{F1}
\]
尤其 \(T\Delta=O(1)\) 也有此式。这里允许 \(u\) 在固定小实段上，不缩成 \(1/T\)。同一筛选同时适用于一切周数。原峰在足够小 \(d\) 下所选权有固定正下端，因 [#302 (13)](../physical-peakturn302/Heat.md) 使未筛的 \(\mu/T\) 均值严格负，删去的近零平台对均值无贡献，半时迹给充分深处一致可积。因而 (F1) 给真实正质量的高频估计。

## 1　整换基后把归一从 \(a\) 改成 \(ax\)

取 \(\alpha=(1+\epsilon/2)^{-1}\)，\(d_0=1/\alpha\)。先只查两类点。一类是分母 \(2\le q\le\alpha Y\) 的最简节点 \(\theta=p/q\)，另一类是
\[
          |Y(\theta-p/q)|\le d_0/q,\qquad 2\le q\le K ,
\]
\(K\) 是任意预先固定的常数。对小 \(s>0,\ |x-1|\le s\) 实，令
\[
  H_{\theta,x}(U)=e^{-axU}\left[
        \sum_i e^{x\mu_i(U)+2\pi i k_i(U)\theta}-h\right].
\]
则在两组点上一致有
\[
                |H_{\theta,x}(Y)|\le C_K e^{C s^{5/4}Y}.          \tag{F2}
\]
指数中的 \(C\) 与 \(K,s\) 无关。证明先在长边复盘 \(|U-Y|\le\rho Y\) 重做 (A2)。此时 \(A(x)-ax\le Cs\)，故
\[
              |H_{\theta,x}(U)|\le C e^{C(sY+|\Im U|^2/Y)} .
\]
具体地，保纵整数的非平凡行实径迹仍可由普通迹减平台支付，E1 的计重误差只须先缩小固定 \(\rho,s\)。普通紧根积分和复点的有限压缩证明不变。

令 \(U_0=Y+2sY,\ L=\sqrt s\,Y/4\)。在 \([U_0,U_0+L]\) 上 \(xU\ge Y\ge T\)。由 (A3)–(A4)，第一组 \(B=0\)，第二组 \(B\le2d_0\)，两根实边 \(qx,U/q-B\) 均大于 \(1+\eta\)。普通迹扣 \(h\) 后，归一只余因子至多 \(C e^{B\Delta/(qx)}\)，因为
\[
 B A(qx)+(a-\kappa\Delta)(U/q-B)qx-axU
                 \le B\Delta/(qx).
\]
平台余项至多 \(C e^{B A(qx)+a(T-xU)}\le C_K\)，故整段模至多 \(C_K\)。

在中心 \(U_0\)、半径 \(L\) 的盘中删去这条实半径。观察点 \(Y\) 到中心的相对距离是 \(8\sqrt s\)，在盘内。开方映到上半单位盘后，观察点为 \(i\sqrt{8\sqrt s}\)。外弧的调和测度为 \(4\arctan(\sqrt{8\sqrt s})/\pi=O(s^{1/4})\)。外弧上模至多 \(C e^{CsY}\)，实缝两侧至多 \(C_K\)。两常数估计即得 (F2)。这里需要 \(s^{5/4}=o(s)\)，用整个复盘的一致粗界会损失这点。

## 2　移心后的实热时多项式

改用 [#307 S10–11](../physical-axialband307/Seams.md) 的二项式筛选。令 \(\beta>0\) 满足 \(e^{\beta d/2}\ge16\)，置
\[
 r=e^{-2\beta D},\quad b_0=r e^{\beta d},\quad n=\lfloor sY/(2\beta)\rfloor,\quad
 Q(v)=\sum_{j\ge b_0n/2}^n {n\choose j}v^j(1-v)^{n-j}
             =\sum_{j=0}^n c_j v^j,\qquad
 f_Y(W)=\mathbf1_{[-2D,-d/2]}Q(r e^{-\beta W}).
\]
在 \(b_0\le v\le1\)，\(1-Q(v)\le e^{-b_0n/8}\)。在 \(0\le v\le b_0/16\)，\(Q(v)\le e^{-b_0n/4}\)。对各项先去符号，再用 \(j\ge b_0n/2\) 放入 \(e^{j-b_0n/2}\) 即有
\[
                   \sum_j |c_j|r^j\le e^{-b_0 n/4}.              \tag{F3}
\]
\(D\) 在选 \(\beta,s\) 之前取足够大，使半时迹 \(Z(Y,1/2)\le e^{C Y}\) 可付深尾。

考虑整函数
\[
  P_\theta(z)=\sum_{i\in\mathcal R} m_i f_Y(W_i)
                           e^{zY W_i+2\pi i k_i\theta}.
\]
在实段 \(|z|\le s_1\le s/2\) 上，
\[
       P_\theta(z)=\sum_{j=0}^n c_j r^j
                 H_{\theta,\,1+z-\beta j/Y}(Y)+O(e^{-c_sY}).      \tag{F4}
\]
为核实，先去掉支撑截断。在 \(W>-d/2\) 用 \(Q\) 的小端界，另付 \(e^{s_1dY/2}\)，再取 \(s_1>0\) 充分小。在 \(W<-2D\) 用 \(|Q(v)|\le(2v)^n,\ 2r<1\)，总权至多
\[
 e^{-2DY(1/2-s_1-\beta n/Y)} e^{-aY/2} Z(Y,1/2).
\]
展开多项式后，\(e^{(1+z-\beta j/Y)YW_i}\) 恰给 (F4) 的归一。所删真实根的未归一热权在所有这些 \(x\) 上均为 \(h+O(h e^{-cT})\)，根的相位为一。超过 E1 区间而未删根时，\(e^{-axY}h\) 本身指数小。固定 \(M\) 后先取 \(s\) 足够小，使这两种误差均为 \(O(e^{-cY})\)。再用 (F3) 即得 (F4)。

因 \(s^{5/4}=o(s)\)，可固定充分小 \(s\) 使 \(C s^{5/4}Y\le b_0 n/8\) 对充分晚层成立。合并 (F2)–(F4)，在两类角度上 \(|P_\theta(z)|\le C_K e^{-cY}\)，\(|z|\le s_1\) 实。复盘 \(|z|\le s_1\) 有 \(|P_\theta(z)|\le C e^{2Ds_1Y}\)，故上下半盘的两常数估计在 \(|u|\le u_0\) 给 \(|P_\theta(iu)|\le C_K e^{-c'Y}\)，指数率与固定 \(K\) 无关。乘回常相 \(e^{iuaY}\) 即得 (F1) 在两类角度上的结论。

现在直接用 [Angle §5](Angle.md) 的插值步骤，以 \(Y\) 代替该节的 \(N\)。截尾按正原权而非复和，G1 仍适用。取该节所需的固定 \(K\)，得全段 (F1)。由同页 (A5)–(A7) 的证明，未再除以筛选总质量的正权有同样的余类和逐格差分上端，\(N\) 可换成 \(Y\)，还可附带 \(e^{iu\mu_i}\) 测试。

## 3　高频可能剩下的宏观热指数与动量

对任一逐层移动的 \(\theta\) 满足 \(Y\operatorname{dist}(\theta,\mathbb Z)\ge1+2\epsilon\)，取子列使 \(t\to t_0\)。由 \(\sum_{\mathcal R}m_i\delta_{(R_i,V_i)}\) 正测度紧性，乘 \(e^{2\pi i k_i\theta}\) 后仍可取复测度弱极限。每个这样的极限都支撑在
\[
                         V=t_0 a_* .                            \tag{F5}
\]
确实，在 (F1) 再移 \(\theta\) 以 \(u'/(Y\sqrt T)\)，取热频率 \(u=v'/T\)，即给筛后 \((R,V)\) 的全部固定 Fourier 读数趋零。筛后复测度紧，故弱趋零。在 \(V<t_0a_*\) 的任一紧支撑上取 \(D\) 足够大、\(d\) 足够小，筛选函数在支撑内距一指数小，于是未筛复极限也消失。另一侧由 \(W_i\le0\) 排除。

若 \(T\Delta\) 有有限极限且 [Spectrum (14)](Spectrum.md) 在所查 \(t_0\) 恰好取等，则原正极限在 \(V=t_0a_*\) 的全部质量已由 Spectrum (4) 的有限全零根给出。在此附加条件下，任意上述周数的复极限都恰为
\[
                   E(t_0)\,\delta_{(0,t_0a_*)}.
\]
这是因为删掉这几份以后，复测度由相应正余测度控制，而后者在 (F5) 上无质量。一般情形未证明 (14) 取等，也没有把 \(W_i\to0,\ -Y W_i\to+\infty\) 的状态归入那几份有限能量根。
