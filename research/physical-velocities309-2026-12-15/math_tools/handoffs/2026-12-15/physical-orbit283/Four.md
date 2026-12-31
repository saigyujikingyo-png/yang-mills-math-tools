# 单边估计只需四点独立

沿 [O1–4](Axes.md) 的真 Wilson 圆、几何、控制域和点规试验。对实得大 \(D\) 表，给定原片、全部角和所需辅助资料后，以下条件只在非中心处要求。有限格均保留 \(H=e^{mE/k}\operatorname{Tr}T^m\)，固定 \(P>0\)。

* 若回拉轴居中且任意四个以内独立，有
\[
 \boxed{\quad
 \|\Pi K_>\Pi\|\le
     \min\{1,C_{B,P}\sqrt H(\sqrt\mu+k^{-P})\} .\quad}               \tag{Q5}
\]
* 若只要求 \(E N_i=0,\ E(N_i\otimes N_j)=0\) 对所有 \(i\ne j\) 成立，右侧可改成
\[
          \min\{1,C_{B,P}\sqrt H(\mu^{1/6}+k^{-P})\}.                \tag{Q6}
\]

故在 \(H=O(1)\) 且单边费用给 \(\mu=o(1)\) 时，连两点不相关也足够。本页没有把 [O16](Signs.md) 的指数结论延伸到有限阶独立。可取依赖未改键的任意轴线，另抽四点独立的公平符号满足 Q5，抽两点独立符号满足 Q6。两式允许 O4 相同的模至多一掩膜。

## 1　可见的两种判决

沿 O2，\(G_i=r_i+b_iN_i,\ \widetilde G_j=V_eG_jV_e^{-1}\)，记
\[
 d_e^2=|G_i-\widetilde G_j|^2,\quad D_V=\sum d_e^2,\quad
 M=\sum u_e v(P_e),\qquad \nu=M/U .
\]
\(u_e=(r_i-r_j)^2+b_i^2+b_j^2\)，在 \(D>L/10\) 上 \(U\ge u_0(B)>0\)，且 \(E\nu\) 限于大 \(D\) 后为 \(\mu\)。对各非负实权 \(w_e\)，取
\[
 Z_w=\sum_e w_e\langle G_i\widetilde G_j^{-1}-1,P_e\rangle .
\]
目标端误判 \(Z_w(q)\ge0\)，源端误判 \(Z_w(S_Gq)<0\)。移回 \(P_e\) 后，两种有害方向的系数分别是 \(G_i\widetilde G_j^{-1}-1\) 和 \(G_i^{-1}\widetilde G_j-1\)。模长 \(d_e\)，实部 \(-d_e^2/2\)。从 \(P_e=1+(P_e-1)\) 直接用 Cauchy，任一误判都要求
\[
                   \sum w_e d_e^2\le 8\sum w_e v(P_e).             \tag{Q7}
\]

Q5 用下面**同一个**判决。若 \(D_V\ge a U\)，取 \(w_e=1\)，否则取 \(w_e=u_e\)。\(a>0\) 是稍后固定的小常数。实作时在原坐标用 \(g_i,V_e\) 来算 \(d_e,D_V,Z_w\)。这些量在同时作 O2 点规回拉时保持对应，且选权只看 \(g,V\)，在 \(S_g\) 下不变。下文的 \(\nu\) 可用穿面真值，始终只出现在证明误判概率的积分里。判决本身不使用 \(\nu\) 选权。

先看无权判决。分解 \(P_e\) 的实虚部。实部损失修正至多 \(M\)，因 \(d_e^2\le 2u_e\)。虚部的二次项绝对值和至多
\[
 \sum b_i b_j\sqrt{2v(P_e)}\le C\sqrt{UM}.
\]
余下是线性和 \(X=\sum_i c_i\cdot N_i\)，单边给两端的系数模长至多 \(b_i\sqrt{2v(P_e)}, b_j\sqrt{2v(P_e)}\)。每点四邻，故 \(\sum|c_i|^2\le CM\)。在 Q6 的条件下已有 \(E_N X^2\le CM\)。因此对 \(0<t\le1\)，任一无权误判且 \(D_V\ge tU\) 的条件概率至多
\[
                          C_B\nu/t^2 .                             \tag{Q8}
\]
若 \(M+C\sqrt{UM}\ge tU/4\)，放大常数即可。其余情形用 \(X\) 的二阶矩。取 \(t=a\) 已处理 Q5 的第一分支。

## 2　二维平行平均

写 \(O_e=\operatorname{Ad}_{V_e}\)，
\[
 x_i=b_i N_i/\sqrt U,\quad
 \mathcal E(x)=\sum_{ij}|x_i-O_e x_j|^2,\quad
 W_2=\sum_e u_e d_e^2/U^2 .
\]
中心点置 \(x_i=0\)。若 \(D_V<aU\)，则
\[
 (1-a)/4\le\|x\|_2^2\le1/4,\quad \mathcal E(x)\le a,\quad
 \sum_e(|x_i|^2+|x_j|^2)|x_i-O_e x_j|^2\le W_2.                     \tag{Q9}
\]
这里 \(U=4\sum b_i^2+\sum(r_i-r_j)^2\)。Q5 的第二分支一旦误判，Q7 给 \(W_2\le8\nu/U\le C_B\nu\)。

每层取最短边长不小于 \(k_*\asymp k\)。对 \(1\le R\le k_*\)，令 \(A_R y\) 在每点平均正向 \(R\times R\) 方盒里的 \(y\)，先沿第一轴后沿第二轴作固定路径的平行搬运回原点。沿每个偏移的定序路望远镜，先取整层二范，再对偏移平均，给
\[
       \|(I-A_R)y\|_2^2\le C R^2\mathcal E(y).
\]
若 \(y_i=c_i' N_i\) 且 \(c_i'\ge0\) 在所给条件下确定，记 \(S=\sum_i (c_i')^2\)。由两点不相关及四点独立分别得到
\[
 E_N\|A_R y\|_2^2=S/R^2,\qquad
 \operatorname{Var}_N(\|A_R y\|_2^2)
          \le C\big(\max_i(c_i')^2\big)S/R^2 .                    \tag{Q10}
\]
第一式只需两点不相关。第二式中 \(A_R^*A_R\) 的对角块是 \(I/R^2\)，非对角块范数至多 \(1/R^2\)，每行至多 \(4R^2\) 个。二次型对角部分确定，非对角项的协方差只有同一无向点对才可能非零，按块平方求和就得第二式。若两只这样的二次型的输入支撑不交，协方差为零，即使两只平均盒输出重合也成立。

下文可在原律扔掉 \(O_P(k^{-2P})\) 质量，使每层同时有
\[
           \|y\|_2^2\le C_{B,P} L\mathcal E(y)
                     \quad\text{对所有向量场 }y .                  \tag{Q11}
\]
这是 [ROT13b 的铺块证明](../physical-rotor260/README.md) 的虚部估计，亦可用 [WSP2](../physical-spingate278/Spin.md) 取二维单槽自旋一。直接从 ROT13b 取 \(g_i=(\sqrt{1-\epsilon^2 |y_i|^2},\epsilon y_i)\)，除 \(\epsilon^2\) 再送零即得。矩阵 Frobenius 差平方是四元数弦平方的两倍。至多 \(O(k)\) 层先提高遗漏指数再取并界。该事件只看原场，不对实得表作概率并界。Q11 只用来处理平均半径碰到周期的余项。

## 3　两点不相关

若 \(D_V<tU,\ 0<t\ll1\)，Q9 给 \(\mathcal E(x)\le t,\ \|x\|_2^2\ge1/8\)。在 Q11 上若事件非空，必有 \(t\ge c_{B,P}/L\)。取 \(R=\lfloor\epsilon/\sqrt t\rfloor\)，\(\epsilon>0\) 小，故 \(R\le k_*\)，且 \(\|A_R x\|_2\ge c>0\)。用 Q10 第一式，
\[
                    \Pr_N(D_V<tU)\le C t .
\]
较大的 \(t\) 只用常数。取无权判决，Q8 与此式取 \(t=\nu^{1/3}\wedge1\)，零时取极限，给 \(C_B\nu^{1/3}\) 的误判上端。按大 \(D\) 次概率积分用 Jensen，再按 O4 各端一次 Cauchy，即得 Q6。

## 4　四点独立

下面证明小 \(D_V\) 分支的误判概率为 \(O_{B,P}(\nu)\)。只需考虑
\[
                  D_V<aU,\qquad W_2\le C_B\nu.                     \tag{Q12}
\]
固定 \(q,\theta\) 及辅助资料。若 Q12 无可能则结束。在 Q11 上取 \(y_i=|x_i|x_i\)，由 Q9 和
\(|\,|v|v-|w|w\,|\le(|v|+|w|)|v-w|\) 得
\[
               \sum_i |x_i|^4\le C_{B,P} L\nu .                    \tag{Q13}
\]
左边只看给定的模长。特别 \(\nu=0\) 时 Q12 不可能。

按模长分解。对 \(j\in\mathbb Z\) 取
\(\phi_j(r)=(1-|\log_2 r-j|)_+\) 于 \(r>0\)，零处取零。置 \(y^{(j)}_i=\phi_j(|x_i|)x_i,\ \rho_j=2^{2j},\ S_j=\|y^{(j)}\|_2^2\)。每点至多两个非零项，且
\[
 \tfrac12\|x\|_2^2\le\sum_j S_j\le\|x\|_2^2,\qquad
 \sum_j\rho_j S_j\le4\sum_i|x_i|^4,\qquad
 \max_i |y^{(j)}_i|^2\le4\rho_j .
\]
映射 \(v\mapsto\phi_j(|v|)v\) 一致 Lipschitz 且与旋转对易。每边至多四项，非零项的 \(\rho_j\le4\max(|x_i|^2,|x_j|^2)\)。故
\[
 \sum_j\mathcal E(y^{(j)})\le C\mathcal E(x),\qquad
 \sum_j\rho_j\mathcal E(y^{(j)})\le C W_2 .
\]
取固定大整数 \(R_0\)，小常数 \(\eta>0\)，令
\[
 R_j=\min\{k_*,\lceil (R_0^2+\eta\rho_j/\nu)^{1/2}\rceil\},
       \qquad Y=\sum_j\|A_{R_j}y^{(j)}\|_2^2 .
\]
若 Q12 成立，
\[
 \sum_j\|(I-A_{R_j})y^{(j)}\|_2^2
             \le C R_0^2 a+C_B\eta .
\]
因此先定 \(R_0\) 大，再定 \(a,\eta\) 小，就有 \(Y\ge c_0>0\)，而 Q10 给 \(E_NY\le 1/(4R_0^2)<c_0/2\)。例如可先要求 \(a\le1/2\)，使 \(\sum S_j\ge1/16\)，再把总误差平方压到 \(1/64\)，此时可用 \(c_0=1/64\)。

把 \(j\) 按奇偶分开，同一组内支撑互不相交，方差按 Q10 求和。两组之间只用 Cauchy，得
\[
 \operatorname{Var}_N Y
   \le C\sum_j\frac{\rho_j S_j}{R_j^2}
   \le C\eta^{-1}\nu\sum_j S_j+C k_*^{-2}\sum_j\rho_j S_j
   \le C_{B,P}\nu
\]
其中最后一步用 Q13。切比雪夫得 Q12 概率至多 \(C_{B,P}\nu\)。这里半径只是估概率的工具，既不选择判决也不参与 Haar 换元。

加上 Q8 的第一分支和 Q11 的原律例外，两端错误概率之和至多 \(C_{B,P}(\mu+k^{-2P})\)。按 \(S_gq\) 落在目标判决集内外拆开矩阵元，换元保 \(dq\,\Lambda_q(dg)\)，两端各用一次 WG2 与 Cauchy，即得 Q5。若不引 Q11，Q10 中把半径一律截在 \(k_*\)，Q6 的概率多 \(O(k^{-2})\)，Q5 的方差式用 \(\sum|x_i|^4\le1/16\) 也只多 \(O(k^{-2})\)。两式仍成立，余项 \(k^{-P}\) 改为 \(k^{-1}\)。
