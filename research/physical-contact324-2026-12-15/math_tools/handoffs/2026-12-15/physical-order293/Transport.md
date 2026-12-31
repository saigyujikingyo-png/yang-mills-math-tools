# 实际平行运输的逐圈平均与消掉周界后的反测

以 [Shell S1](Shell.md) 的 \(K_i=T_iW_{d_i}T_i^{-1}\) 为例，\(\theta_i,N_i\) 为其角度和共同根标架中的单位虚轴。允许直接用 \(H_{2d_i}H_{d_i}^{-1}\)，也允许用管外绕路。在 [Angular §1](Angular.md) 的一般厚壳布局中，只要回根路径只读给定外部或先前组，下列只用条件上下端的各步同样成立。路径平均在**同一份原场**上做，不新抽经过的边。

## 1　每步取有限条实际闭路

把颜色 \(v\in S^2\) 沿第 \(i\) 只环绕 \(j\) 次，就得到 \((\operatorname{Ad}K_i)^jv\)。取
\[
             q_i=\lceil 4/|\sin\theta_i|\rceil,\qquad
              j=0,\ldots,q_i-1\quad\text{等权}.
\]
两极在原律下为零测。每一步只由迹决定可用的圈数。按 \(i=1,\ldots,m\) 依次独立选整数，记颜色密度的最终平均为 \(P_U\)。它将 \(\nu\) 保持为 \(\nu\)，给定原场后的私币与原场的条件重抽是两种操作。以下的平方与熵均相对于颜色球面，物理度量和格形状只通过原场律进入。

在 \(L^2(S^2,\nu)\) 的 \(\ell\) 次球谐上，\(D_{i,\ell}\) 为这 \(q_i\) 个推前的平均，\(P_{U,\ell}=D_{m,\ell}\cdots D_{1,\ell}\)。用 [第 278 轮 WB 的球谐分解](../physical-spingate278/Batch.md)，维数 \(a_\ell=2\ell+1\)，沿轴 \(N_i\) 的权 \(r=-\ell,\ldots,\ell\)。固定轴时第 \(r\) 权的特征值模为
\[
        \left|q_i^{-1}\sum_{j=0}^{q_i-1}e^{2\mathrm i jr\theta_i}\right|
          \le\min\{1,(q_i|\sin(r\theta_i)|)^{-1}\}.
\]
相邻两权中至少一项满足 \(|\sin(r\theta_i)|\ge|\sin\theta_i|/2\)，这是正弦差角公式的三角上界。取 \(\ell\) 对不交相邻权，至少 \(\ell\) 个特征值模不超过 \(1/2\)。故对每个 \(\ell\ge1\) 都有
\[
 \frac{1}{a_\ell}\operatorname{Tr}(D_{i,\ell}^*D_{i,\ell})
          \le1-\frac{3\ell}{4(2\ell+1)}\le3/4.                      \tag{T1}
\]
固定 \(\theta_i\) 后以均匀轴平均，Schur 引理将 \(D^*D\) 的均值换成这一纯量乘恒等。对真实条件轴密度若有下界 \(c_i(B)\)，分出这份均匀分量，其余只用算子范至多一。逐步给 \(B\) 及先前组后，\(D^*D\) 的均值至多 \((1-c_i(B)/4)I\)。因而对未归一 Hilbert–Schmidt 范数有
\[
 E[\|P_{U,\ell}\|_{\rm HS}^2\mid B]
       \le a_\ell\prod_i(1-c_i(B)/4).                               \tag{T2}
\]
这允许回根路径使用先前组的键，且不要求 \(D_{i,\ell}\) 可交换。

* 若各 \(l_i\ge\delta\beta\) 是 [Angular A1](Angular.md) 的私段长度，则对每份记录和非极角可取 \(c_i\ge\kappa=e^{-6\pi^2/\delta}\)。令 \(\rho=1-\kappa/4<1\)。在 T2 中积至多 \(\rho^m\)。此情形环数、尺度与形状任意，只需指定的私段和无共面组。
* 对 [Shell S11–13](Shell.md) 的全轴表，含 \(d_m/\beta\to0\) 时，给 \(B\) 与积均匀轴比较，按 T1 对积律用 T2 取 \(c_i=1\)。故
\[
        E\|P_{U,\ell}\|_{\rm HS}^2\le (1+\epsilon)a_\ell(3/4)^m.     \tag{T3}
\]
这里积分了真实记录，取 \(\rho=3/4\)。没有断言任意外力中可取 \(c_i=1\)。

令 \(J\ge1\)，
\(L_J=\sum_{\ell=1}^J a_\ell\|P_{U,\ell}\|_{\rm op}\)。当球面函数 \(f\) 只含这些阶及常数时，
\[
 \|P_U f-\nu f\|_\infty\le L_J\|f-\nu f\|_1,\qquad
                    E L_J^2\le C(1+\epsilon)J^5\rho^m .            \tag{T4}
\]
第一式由球谐再生核，标准正交基在每个点的模平方和因旋转不变而恒为 \(a_\ell\)，故该阶积分核绝对值至多 \(a_\ell\|P_{U,\ell}\|_{\rm op}\)。第二式在二范中取三角，用 \(\sum_{\ell\le J}a_\ell^{3/2}\le C J^{5/2}\)。厚壳版本取 \(\epsilon=0\)，且期望可条件于 \(B\)。

由此得到同一份场上对**事后挑选**的任意截阶函数、任意非负截阶密度 \(p\) 同时成立的
\[
 \operatorname{Var}_\nu(P_U f)\le L_J^2\operatorname{Var}_\nu f,\qquad
 {\rm Ent}_\nu(P_U p)\le 2L_J^2\,{\rm Ent}_\nu p .                   \tag{T5}
\]
用 \(\log z\le z-1\) 及 \(\|p-1\|_1^2\le2{\rm Ent}_\nu p\)。可将比例上端各截在一。取 \(J=\lfloor\rho^{-m/10}\rfloor\) 使共同系数的期望至多 \(C(1+\epsilon)\rho^{m/2}\)。不必先算自旋间相关性。有限路径数不可能把点质量变成连续密度，T5 的截阶不能凭这段推导删去。

**实际绕行长度。** 对 S1，单行 LD3 给
\(\Pr\{|\sin\theta_i|\le t\sigma_i\}\le Ct^3\)，\(0<t\le1\)，两极都计，\(\sigma_i=\min(1,\sqrt{d_i/\beta})\)。因而 \(\|q_i\|_p\le C_p/\sigma_i\) 对 \(1\le p<3\) 成立。用 S1 的两种指定回根路径，\(K_i^j=T_i W_{d_i}^jT_i^{-1}\) 中间折回抵消，最大原步数 \(L_{\rm path}\) 满足
\[
 \|L_{\rm path}\|_p\le C_p\sum_i d_i/\sigma_i
                   \le C'_p(d_m+\sqrt{\beta d_m}).                  \tag{T6}
\]
特别 \(d_m=o(\beta)\) 时，连全菜单的最大长度都是 \(o_{L^p}(\beta)\)。这一步反复利用同一条路径，热时间不能按所走总步数作独立相加。

## 2　所有球谐的投影版本

若在每只实际环上取从零到 \(q-1\) 的平均，再令 \(q\to\infty\)，则几乎每场的每一只环在每个整数自旋只留下零权投影 \(P_{i,\ell}\)，秩一。因为 \(\theta_i/\pi\) 有密度，给任意有限场表时没有非零整数权共振。由球谐稠密及收缩得强极限。这是绕当前真实轴作均匀旋转的通道。对 \(\ell=1\) 就是 [A5](Angular.md) 的 \(P_i\)。记整批极限为 \(P_U^\infty\)。

在积均匀方向下，固定第一只投影的平方 HS 范为一，之后每次平均给因子 \(1/a_\ell\)。所以
\[
 E\|P^\infty_{U,\ell}\|_{\rm HS}^2
                  \le(1+\epsilon)a_\ell^{-(m-1)}                    \tag{T7}
\]
在 S11–13 的条件下成立。若 \(m\ge6\)，T4 的和可以取到无穷。二范三角给
\[
 E\left(\sum_{\ell\ge1}a_\ell
                    \|P^\infty_{U,\ell}\|_{\rm op}\right)^2
                    \le C(1+\epsilon)3^{-(m-1)}.                   \tag{T8}
\]
这里 \(\sum_{\ell\ge1}a_\ell^{1-(m-1)/2}\) 在 \(m=6\) 已收敛。绝对一致收敛的连续核由有限球谐上的作用唯一确定，故 T5 对所有二范函数及有限熵密度成立，点质量的输出也有连续密度。T8 是无限平均的结论，没有为无限次数指定有限路长。

在 T2 的厚壳情形，可在给 \(B\) 和先前组后，用 \(r_i\le\kappa^{-1}\) 使每一步额外投影的二次型均值至多 \(\kappa^{-1}I/a_\ell\)，或用 \(r_i\ge\kappa\) 取得 \((1-2\kappa/3)I\)。从第二只投影起，前五步用前者，其后用后者，故 T8 的右端可换为
\(C\kappa^{-5}(1-2\kappa/3)^{m-6}\)。该版本在给定 \(B\) 后仍成立，允许先前组决定后面的共轭。

## 3　不用重复绕行时发生什么

若每一步只选不绕和绕一次，各以一半概率，在伴随表示上单步是 \((I+\operatorname{Ad}K_i)/2\)，奇异值为 \(1,|\cos\theta_i|,|\cos\theta_i|\)。不论各轴如何，在同一场上有
\[
  1-\sigma_{\min}\!\left(\prod_i (I+\operatorname{Ad}K_i)/2\right)^2
                      \le\sum_i\sin^2\theta_i .
\]
更一般地，步内任意选 \(0,\ldots,h_i\) 的概率平均，非轴向奇异值是相位平均的模。取两个独立次数 \(J,J'\)，其平方等于
\(E\cos(2(J-J')\theta_i)\ge 1-2h_i^2\theta_i^2\)。最小奇异值的乘积给
\[
 E[1-\sigma_{\min}^2]\le C\sum_i h_i^2d_i/\beta                      \tag{T9}
\]
于确定上限 \(h_i\)，由 S6 即得。尤其 \(d_m=o(\beta)\) 且每步只绕有界次时，方向轴再分散，真实平均的三个奇异值也一同趋一。因此 A5–6 的径向归一化和 T1 的增大圈数都是有实际效果的操作。

## 4　将周界热因子除回后，整批不产生固定损失

这里改用真实管外 \(\mathcal O\)，不再给角度。仍用 S1，要求
\(d_m\le A\beta\)。取任意事先选定的最高权 \(j\ge1\)，允许随格增长，满足
\(\lambda_j d_m/\beta\le A\)，\(\lambda_j=j(j+2)\)。写
\[
 t_i=8g d_i/\beta,\quad z_i=e^{-\lambda_j t_i/2},\qquad
 \Delta_i=\left\|z_i^{-1}E[\pi_j(W_{d_i})\mid\mathcal O]-I\right\|_{\rm op}.
\]
则
\[
              E\Delta_i^2\le C_A j^2(d_i/\beta)d_i^{-1/12}.         \tag{T10}
\]
由 S4 与 \(|t_D-t_i|\le C s_i^2/n_i\)，以 \(z_i\pi_j(M_i)\) 为中心的矩阵误差一阶平均至多
\(C_A((js_i)^3+(js_i)^2)/n_i\)。两边矩阵为收缩，\(z_i\ge c_A\)，故平方平均亦同阶。S3 加 \(\|\pi_j(M_i)-I\|\le j\,\theta(M_i)\) 给 T10。逆读取伴随，同一 \(\Delta_i\) 可用。

给一份词 \(F\)，它是若干 \(\pi_j(K_i)^{\pm1}\) 与任意 \(\mathcal O\) 可测收缩矩阵的有序乘积。每个 \(i\) 最多出现一次，次序任意，地址与符号可由 \(\mathcal O\) 选取。把各 \(\pi_j(K_i)^{\pm1}\) 换成 \(I\) 得 \(F_0\)，用到的指标为 \(S_F\)。则有同时上端
\[
 \boxed{\quad
  E\sup_F\left\|\left(\prod_{i\in S_F} z_i^{-1}\right)
                      E[F\mid\mathcal O]-F_0\right\|_{\rm op}^2
                  \le C_A j^2(d_m/\beta)d_m^{-1/12} .\quad}          \tag{T11}
\]
先取词内最大指标 \(i\)，给 \(\mathcal O,D_1,\ldots,D_{i-1}\)，其它项全部已知。把对应因子换成 \(z_i I\)，给定的 \(T_i\) 共轭不改范数，误差至多 \(z_i\Delta_i\)。逐个从大到小做，除去所有标量，误差由
\[
     e^{\lambda_j\sum_i t_i/2}\sum_i\Delta_i
                       \le C_A\sum_i\Delta_i
\]
同时控制。取二范三角再对 \(d_i^{1/2-1/24}\) 求几何和，得到 T11。每个次序中的收缩矩阵可把相邻者合并，所需的上确界取有限个紧矩阵空间上的上确界即可。允许任意基于外部的混合，不能据实得轴在词间挑选。

例如对所有 \(K_i\) 依次独立选择走或不走，对应伴随颜色取 \(j=2\)。整体平均的条件矩阵除以
\(\prod_i(1+e^{-4t_i})/2\) 后到 \(I\) 的均方偏差由 T11 控制。该结论在 \(d_m\asymp\beta\) 也成立。它直接反查把同一时间窗内的角向压缩读作除掉周界以后仍有固定净损失的推断。读同一个 \(K_i\) 多次不能按次数除回热因子，例取 \(K_i K_i^{-1}\) 即可。若 \(d_m/\beta\to\infty\)，除法的稳定性也未建立。
