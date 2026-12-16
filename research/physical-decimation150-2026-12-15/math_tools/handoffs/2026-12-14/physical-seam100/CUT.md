# 两张完整片与两条厚带的最大独立亲和度

以下全在同一有限格。亲和度为 \(\int\sqrt{dP\,dQ}\)，对数为自然底。
对任意两栏概率 \(P(dx,dy)\) 定义
\[
 \lambda(P)=\sup_{\mu,\nu}\operatorname{Aff}(P,\mu\otimes\nu).
\]
取掉与边缘奇异的部分只会提高归一后的上确界。对于有联合密度的表，
这就是**逐元**开根的算子范数，由振幅非负，实或复测试给同一值。
两边各加任意私人随机数再局部处理只能提高 \(\lambda\)。
共享随机数若不向两边同时明示，不能这样用。

## 1　一次等距比较

以最高根归一的普通 Gauss 转移幂记作 \(T_j\)，
\(K_j=\operatorname{Tr}T_j\)。它们是对称正半定收缩，有非负核。
在周期 \(L\) 的真圆上取两片 \(x=X_0,y=X_b\)，以及外侧两带
\([-q,0]\) 与 \([b,b+q]\)。记 \(c=L-b-2q>0\)，\(b,q>0\)，
外端 \(u=X_{-q},v=X_{b+q}\)。全为整数格步。
写 \(\lambda_0,\lambda_q\) 分别为原两片、两带的最大独立亲和度。则
\[
  \boxed{\quad \lambda_q\le\lambda_0,\qquad
       \lambda_0^2\le\lambda_q
        \sqrt{\langle g,T_{b+2q}g\rangle/K_L}
       \le\lambda_q\sqrt{K_c/K_L},\quad g(u)=\sqrt{T_c(u,u)} .\quad}       \tag{1}
\]
允许分别取只读各侧内部的任意小带代替右边的 \(\lambda_q\)，
此时只保留后两项不等式。各自的规变可独立，分母保留普通全迹。

事实上，四片联合律和两片律是
\[
 P_4= T_q(x,u)T_b(x,y)T_q(y,v)T_c(u,v)/K_L,\qquad
 P_2=T_b(x,y)T_{c+2q}(x,y)/K_L .
\]
给四片后，各自的内部条件路径（含时间键）只读同侧两片，
故四片和两整带给相同的 \(\lambda_q\)。用 \(Z=T_qg\) 和概率核
\(D_x(u)=T_q(x,u)g(u)/Z(x)\) 在独立试律两侧各自生成其外端。
按对角 Cauchy，\(a=T_c(u,v)/(g(u)g(v))\in[0,1]\)，
\(r(x,y)=E_{D_xD_y}a=T_{c+2q}(x,y)/(Z(x)Z(y))\)。
真条件律对 \(D_x D_y\) 的密度是 \(a/r\)，
亲和度 \(E\sqrt a/\sqrt r\ge\sqrt r\)。零核处按支集读。
对非负单位振幅 \(f,h\)，
\[
 (\int fh\sqrt{P_2})^2\le
  \left(\int fh\sqrt{P_2}\sqrt r\right)
  \left(\int fh\sqrt{P_2}/\sqrt r\right)
 \le\lambda_q\sqrt{\langle Z,T_b Z\rangle/K_L}.
\]
末式对第二积分把 \(f(x)h(y)\) 整体用一次 Cauchy。
由 \(0\le T_{b+2q}\le I\) 得 (1)。
其中间常数至少一，因为 \(T_c(u,v)\le g(u)g(v)\)。
真空路径的无穷补弧在正首根简单时直接有 \(a=r=1\)。

## 2　从一次真假检验到任意独立律

记 \(R=P_X\otimes P_Y\)，\(E\) 是判断为真配的事件。则
\[
              \lambda(P)\le \sqrt{P(E^c)}+R(E)^{1/4}.                 \tag{2}
\]
在 \(E^c\) 用 Cauchy。在 \(E\) 上把 \(fh\sqrt{P}\) 写成
\[
  (P f^2/P_X)^{1/4}(P h^2/P_Y)^{1/4}
  (f^2h^2)^{1/4}(P_X P_Y)^{1/4}
\]
用 Hölder，前三个因子四次方的全积分均为一。
若所有 \(y\) 的 \(P_X(E_y)\le e\)，直接以 \(P f^2/P_X\)
为一个平方项给第二项 \(\sqrt e\)。
(2) 中不需要对恶意试律另作平衡或独立同分布假设。
两边各用私有随机数作测试时，在扩充的表上用 (2)。
因此能直接把厚带的两类误差代入 (1)。上端针对所有两栏独立律，
毋须猜中一张真空片的密度。

对任意 \(r\) 项非负乘积混合 \(Q\)，开根的次可加性给
\[
    1-\operatorname{TV}(P,Q)\le\operatorname{Aff}(P,Q)
                           \le \sqrt r\,\lambda(P).                 \tag{3}
\]
更一般地，设 \(W\) 是两侧各自带辅助指标的 Hilbert 张量。
以 \(W\) 在固定原坐标上的辅助二范数为 \(\sqrt Q\)。
若 \(W\) 的左右 Schmidt 秩至多 \(r\) 且 \(\|W\|_2=1\)，
逐点用三角不等式再按奇异值求和，同样得 (3)。
不把任意带符号密度的秩与其开根的秩混用。

## 3　同一物理盒的费用

令原物理周期 \(R\) 为四轴共同边，\(L=R d_N\)。
若 \(b+2q\le L/4\)，谱凸性给
\[
    0\le\log(K_c/K_L)\le {2(b+2q)\over L}\log K_{L/2}.             \tag{4}
\]
原盒 [第84轮矩形](../../2026-12-12/physical-axis84/RECTANGLE.md)
给 \(\log K_{L/2}\le C R^3\)，故费用至多 \(C R^2(b+2q)/d_N\)。
例如将物理时间从 \(R/2\) 缩到固定正时长，迹单调，
再用每体积的同裸参数压强差上端。只用 (1) 第一根号中的原三核量时
不必加 (4)。这些比较没有假设空间混合。
