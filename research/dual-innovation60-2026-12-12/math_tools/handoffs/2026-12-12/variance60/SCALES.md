# 逐输出点的多尺度局部协方差

本节用 [bulk-box60 的原面条件矩](../bulk-box60/WINDOW.md) 和[带热观测的版本](../bulk-box60/POSTERIOR.md)，以及 [heat-variance59 的轨道梯度分解](../heat-variance59/POSTERIOR.md)。时间 \(t\) 表示原边独立群热噪声，生成元 \(\Delta/2\)。本节的先验是原四维各向同性 Wilson 律，群为固定紧连通半单矩阵群，度量用忠实酉表示的归一化实迹。假设与 bulk-box60 (193) 一致。所选原格子图的顶点数 \(N\ge L^{\epsilon_0}\)，\(\beta\asymp\log L\)，\(\lambda=e^{-2ct}\)，\(\epsilon_t=e^{-ct/2}\) 小于任意固定 \(\beta\) 逆幂。

## 1　结论

任意固定 \(0<\delta<1\)，[bulk-box60 (195)](../bulk-box60/POSTERIOR.md) 的两项可以取为
\[
 \boxed{\quad
      A(t)=C_{G,\delta}\lambda^2\beta^{-2+\delta},\qquad
      B(t)=C_{G,\delta}N\lambda^2(\beta^{-4+\delta}+e^{-2\sigma t}).
      \quad}                                                        \tag{15}
\]
这里首项作用于单位矩阵，第二项仅为整个正余项的一次迹费用。各量对每个固定输出点 \(y\) 一致。更具体地，记 \(P_y\) 为真实后验，\(Z=\nabla_y\log p_q(y)\) 为轨道核的对数导，
\[
       Z=z_0(y)+Z_1+Z_2,\qquad
        E_{P_y}e^{u\cdot Z_1}\le e^{A(t)|u|^2/2},\qquad
                E_{P_y}|Z_2|^2\le B(t).                            \tag{16}
\]
\(z_0\) 仅依赖 \(y\)。因而 [UNIFORM (14)–(20)](../heat-variance59/UNIFORM.md) 及 [JOINT (24)–(29)](../heat-variance59/JOINT.md) 均可用 (15)，常数按固定倍数增大即可。相比一次大盒着色，局部项的 \(\beta\) 幂降低了 \(4-\delta\)。共同费用仍用原壳尺度。本结论不改变已证的全二范数收缩指数 \(\eta<2\)。

## 2　各个固定中间尺度的壳条件矩

记 \(\mathcal E_{p,\gamma}\) 为以原面 \(p\) 起点为中心，半宽 \(\lceil\beta^\gamma\rceil\) 的盒外原边信息，即非两端均在盒内的链接。令
\[
 d_p=\chi_\pi(U_p)-\dim\pi+c_\pi\dim\pi/(4\beta),\qquad
 b_{p,\gamma}=E_{P_y}[d_p\mid\mathcal E_{p,\gamma}] .
\]
只取有限组固定表示，按实内积处理共轭配对。以下用 \(\|\cdot\|_{m,*}\) 表示给定 \(y\) 时 \(P_y\) 乘观测图顶点中均匀锚点 \(x\) 的 \(L^m\) 范数。对任意固定的面取向、相对偏移及 \(p=p(x)\)，有
\[
    \|b_{p,\gamma}\|_{m,*}
          \le C_{m,\gamma,\epsilon}\beta^{-1-2\gamma+\epsilon},
       \qquad 0<\gamma\le1/2,\quad 1\le m<\infty .                  \tag{17}
\]
还用 \(b_{p,0}=d_p\)，同一上端可取 \(\epsilon=0\)。该初值来自 [SKELETON (32)](../bulk-next58/SKELETON.md) 及 [AUDIT (A4)](../heat-variance59/AUDIT.md) 的给定输出点高尾，或 bulk-box60 (194) 的单面矩。特征标的一阶导在单位元消失，所以模长只花 \(C|I-U_p|^2+C/\beta\)。

说明 (17) 的中间指数。取 \(0<\alpha<\gamma\)，在 bulk-box60 [WINDOW 第 4 节](../bulk-box60/WINDOW.md) 的局部方向中用 \(R=\lfloor\beta^\alpha\rfloor,\ a=\beta^{-1/2+s}\)，\(s>0\) 充分小，满足 \(\alpha+2s<1/2\)。任意固定倍的方向盒都包含于外盒之内，故条件分部积分有效。局部框架存在性及后验矩形估计对所有 \(0<\alpha<1/2\) 有效。该文第 4 节为了最终指数先选了 \(\alpha>1/4\)。这里直接核对其 (190)–(191) 右端，在较小的 \(\alpha\) 上保留较大的误差。核的确定几何估计 (171)–(182) 只要 \(R(aR)^J\le1\)，可取固定充分大的 \(J\)。记 \(\ell=\log(2R)\)，由 (191) 的同一次条件积分，
\[
 \begin{split}
  \left\|E_{P_y}[\beta F^2\mid\mathcal E_{p,\gamma}]
                               -\tfrac12\right\|_{m,*}
      &\le C_m\big(R^{-4}+a^2\ell+aR^{-3}+\ell/\beta\\
      &\hspace{20mm}+\beta a^2/R^2+\beta a^4\ell^2+a^2R^2/\beta\big)
         +O(\beta^{-3})\\
      &\le C_m\,\beta^{-2\alpha+4s}\ell^2 .
 \end{split}                                                       \tag{18}
\]
这里 \(F\) 是 \(F_p^{\rm raw}=\Pi(U_p-I)\) 的一个固定单位颜色分量。非规范不变的外热势按 [bulk-box60 POSTERIOR 第 2 节](../bulk-box60/POSTERIOR.md) 逐边求导，额外费用比每个固定逆幂都小。所有 \(x\) 先固定，再用同一后验作条件积分，最后取平均。每一项上界对 \(0<\alpha<1/2\) 均成立。

同一方向 \(Z'\) 记 \(J_{Z'}=Z'S_y-\beta^{-1}\operatorname{div}Z'\)，\(S_y\) 是后验总作用。由 (190) 有
\[
 \|\sqrt\beta(F-J_{Z'})\|_{m,*}
       \le C_m(\beta^s/R+\beta^{-1/2+2s}\ell+\beta^{-1+s}R)
                  +O(\beta^{-3})\le C_m\beta^{-\alpha+2s}\ell .
\]
对 \(X=\sqrt\beta F\)，条件均值 \(E_{P_y}[X\mid\mathcal E_{p,\gamma}]\) 有同一矩上端，因为 \(J_{Z'}\) 的条件均值为零。再用 WINDOW 第 5 节的
\[
 E_{P_y}[X^3\mid\mathcal E_{p,\gamma}]
       =E_{P_y}[X^2\sqrt\beta(F-J_{Z'})+2X(Z'F)\mid\mathcal E_{p,\gamma}]
\]
以及 \(Z'F\) 到确定主项的误差 \(O_m(a)\)，得左侧矩上端 \(C_m\beta^{-\alpha+2s}\ell\)。极化后，特征标的二阶贡献误差为 \(O_m(\beta^{-1-2\alpha+4s}\ell^2)\)，三阶为 \(O_m(\beta^{-3/2-\alpha+2s}\ell)\)，四阶余项为 \(O_m(\beta^{-2})\)。取 \(\alpha\) 靠近 \(\gamma\)，再取 \(s\) 充分小，得 (17)。以上取固定的有限组 \(\gamma\) 即可，不需指数趋近时常数一致。所有证明也可去掉输出热势后用于原律。

## 3　嵌套壳差与有限次数截断

固定 \(\theta>0\) 足够小，使 \(8\theta<\delta\)。取一个有限的确定分割
\[
           0=\gamma_0<\gamma_1<\cdots<\gamma_J=1/2,
                   \qquad \gamma_j-\gamma_{j-1}\le\theta .
\]
写 \(b_j\) 为全体面和表示的 \(b_{p,\gamma_j}\) 表。对每个 \(p\)，盒外信息递减。令 \(T_j=\beta^{-1-2\gamma_{j-1}+2\theta}\)，\(c_{j-1}\) 为把 \(b_{j-1}\) 的各面表示块投到半径 \(T_j\) 的球得到的向量，定义
\[
  v_{j,p}=c_{j-1,p}-E_{P_y}[c_{j-1,p}\mid\mathcal E_{p,\gamma_j}].
\]
由条件期望的塔式法则，\(d=\sum_{j=1}^J v_j+b_J+e\)。对任意预定 \(M\)，
\[
        E_{P_y}\|e\|^2\le C_{\theta,M}N\beta^{-M}.                   \tag{19}
\]
确实 (17) 取 \(\epsilon=\theta\)，对每层有
\[
     E_*|b_{j-1,p}-c_{j-1,p}|^2
       \le T_j^{2-m} E_*|b_{j-1,p}|^m
       \le C_m T_j^2\beta^{-m\theta}.
\]
取足够大的固定 \(m\)，再用每面的条件投影收缩、有限个取向和层数，便得 (19)。末层由 (17) 直接有
\(E_{P_y}\|b_J\|^2\le C_\delta N\beta^{-4+\delta}\)。

对每个 \(j\)，把第 \(j\) 层盒用 \(C\beta^{4\gamma_j}\) 种颜色隔开。对同色盒给定共同外部，原作用与乘积热核保持盒内条件独立。虽然 \(b_{j-1,p}\) 的定义条件于整个较小盒的外部，实际条件均值只依赖接触小盒的面上那些外边和给定的热输出，因为固定外部后的原作用具有最近邻面相互作用。该外边薄层对充分大 \(\beta\) 已在第 \(j\) 个大盒内。首项 \(b_{0,p}=d_p\) 只读该面。故同色的 \(v_{j,p}\) 在给定共同外部后仍分别中心化且独立。依次用有界变量的指数矩和颜色间 Hölder，对任意实向量 \(u\) 得
\[
 E_{P_y}\exp(u\cdot v_j)
   \le\exp\left(C\beta^{4\gamma_j}T_j^2|u|^2\right)
   \le\exp\left(C\beta^{-2+8\theta}|u|^2\right).
\]
对 \(J\) 层再用一次 Hölder，额外常数只依赖 \(\delta\)。由 [POSTERIOR (7)](../heat-variance59/POSTERIOR.md) 的有界线性算子及轨道核余项，取局部和 \(\lambda B(y)\sum_j v_j\) 为 \(Z_1\)，其余随机项为 \(Z_2\)。这正是 (15)–(16)。

## 4　联合标记及物理间距

给 \(J_0-\Omega-Y_t\) 的任意规范不变标记，设 \(D_0=I(J_0;\Omega)<\infty\)。按 [JOINT (24)](../heat-variance59/JOINT.md) 用 (16) 的指数矩作相对熵变分，有
\[
    I(J_0;Y_t)\le C_{G,\delta}
         \big[\lambda^2\beta^{-2+\delta} D_0
                +N\lambda^2(\beta^{-4+\delta}+e^{-2\sigma t})\big]. \tag{20}
\]
在整格 \(N=L^4\) 取 \(N\lambda^2=b_R\beta^{4-\delta}\)，先固定 \(R,b_R>0\)。对 [MARKER (44)](../heat-variance59/MARKER.md) 每隔 \(h\) 步抽一个中介的标记，\(b=O(L)\)，代入得
\[
     I(J_0;Y_t)\le C_{G,\delta} b_R
         \left[1+\beta^2\log(1+C_G\beta)
                         \frac{\lceil b/h\rceil}{L}\right]+o_R(1).
\]
因此只需 \(h/(\beta^2\log\beta)\to\infty\) 就能使方括号附加项消失。若 \(b\) 为固定正物理长度的步数，还能同时取 \(h/b\to0\)，保留该页的全部方向重构精度。对 [COMPRESSION (57)](../heat-variance59/COMPRESSION.md) 的精确重抽，只需将 \(\lceil b/h\rceil\) 换成一。若希望在原律上用后验副本，(17)–(19) 去掉外热势后还给该文 (61) 的 \(K\) 换成 \(C_\delta\beta^{-2+\delta}\)、远壳项换成 \(C_\delta\beta^{-4+\delta}\) 的版本。次数及 \(\beta\) 幂改进不解除 [FOLD](../innovations59/FOLD.md) 中原有的短圆热迹和扭转费用条件。

## 5　相同指数下的高信息对照

在 [CONTROL (30)–(36)](../heat-variance59/CONTROL.md) 只把第一组两个参数换成 \(\tau_\pm=2\beta\pm2\)，其余构造不变。单面 \(A=\beta(1-x)\) 的指数矩与极限 Gamma 律仍然相同，\(E_{\tau_\pm}A=3/4+O(\beta^{-1})\)。因 \(d'(\tau)=\operatorname{Var}_\tau x\asymp\beta^{-2}\)，两参数下 \(x\) 均值相差 \(\asymp\beta^{-2}\)，远条件残差逐点也是 \(O(\beta^{-2})\)。在该文 (31)–(33) 把 \(\beta^{-8/3}\) 全部换成 \(\beta^{-4}\)，单圈的高热时间密度一阶范数差改为 \(C\lambda\beta^{-2}\)，证明逐行保持。于是半衰期为 \((\log n-4\log\beta)/(4c)+O(1)\)，而其 (36) 仍按 \(\beta\) 发散。这个后验对照没有四维 Wilson 原作用，不能据此断言本节的真实上界已最优。
