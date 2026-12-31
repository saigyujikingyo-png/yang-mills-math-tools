# 用局部导数检验给开核构词，能量可到固定小常数

本页再推进 [WI2–3](Boxes.md)。在任意后选单盒上，控制仍可读所有许可近处键。若校正后角幅足够小，能量条件可放到固定小常数。与 WA3 不同，构词也使用 [IS1–17](Score.md) 的平滑角和非三角换元。需要同时保留换元的两个 Jacobian。

## 1　条件和结论

保留 [正文的两窗、限序、几何及三组反查](Boxes.md)，设校正后非恒等转动落在某一改层同一只半边 \(n\) 的正方形内，取同心的 \(Q\) 半边 \(4n\)。给 \(\gamma>0,\ h_i=2\theta_i\mathbf1_{\theta_i>\gamma}\)，\(\mu=\rho\sum h_i^2\)。允许盒和二幂 \(D\) 依 \(c,g\) 后选，要求
\[
 D\le \min(\lambda n,R),\quad n^2D^2\le C_0'L,\qquad
                    \rho E+\rho m/D^2+\mu\le\delta .             \tag{IW1}
\]
先取 \(D\ge 2^{16}\)。小 \(D\) 情形见下。给定 \(p,C_0'\)，存在固定的 \(\lambda,\gamma,\delta,\eta>0\)，在 IW1 所有配对上有 WI3，常数与表、掩膜无关。特别地，任一固定 \(C_0\)，有 \(c_0,\gamma_0>0\)，使
\[
 \boxed{\quad n\le C_0 L^{1/4},\qquad
           \Theta\le\gamma_0,\qquad E\le c_0
          \quad\Longrightarrow\quad \text{WI3}.\quad}          \tag{IW2}
\]
只需先扩盒至 \(n\asymp L^{1/4}\)，选 \(D\) 为不超过 \(\min(\lambda n,R)\) 的最大二幂。\(D\to\infty\)，面数符合 IW1。若 \(D\asymp\lambda n\)，用 \(m\le Cn^2\Theta^2\)。若 \(D\asymp R\)，用 \(\rho m/D^2\le C\ell n^2\Theta^2/L=o(1)\)。取 \(\gamma_0\le\gamma\) 依 \(\lambda,\delta\) 足够小、\(c_0\) 足够小即证。更一般的 IW1 也容许 \(\rho\) 很小时稀疏的大角。

## 2　付掉大平滑费用

在 \(Q\) 内用 [IA1、IA7](Arcs.md) 的
\(A=\operatorname{pr}_\gamma(\operatorname{Im}g)\)，\(K_r,M_r,X_r\)，取 IS1 的 \(\zeta_D\)。
\[
         J_D=\int_{u_1}^{\infty} K_{r(u)}\,
                              \frac{\zeta_D(u)\,du}{\pi u}.
\]
只读 \(c,g\) 和过去墙，补入不改动的键即可。任给固定 \(\xi>0\)，取 \(\lambda,\gamma,\delta\) 依 \(\xi,p,C_0'\) 足够小，按 IS13、IS17 直接有
\[
             \nu\{\text{IW1},\ J_D\ge\xi\}\le C k^{-\eta} .       \tag{IW3}
\]
确实 IA3 好集上两端导数差乘 \(\rho\) 等于 \(2J_D\) 加上 \(O_p(\sqrt{\rho E+\rho m/D^2+\mu+\gamma}+\lambda)\)，故一端达到固定门槛。IA2 和 IS17 即给上端。未用 WA1、IS14 或 \(E\ell\) 小的条件。

在 \(J_D<\xi\) 内令 \(D'=D/256\)。因 \(\zeta_D=1\) 至 \(D/3\)，有
\[
                       \sum_{s\le4D'}\bar K_s\le C\xi             \tag{IW4}
\]
（二幂 \(s\)）。这里和式的起点是 \(s=1\)。所有 \(\bar M_s\) 同样受控。下一步只在单个槽的中点使用此界，不需要该中点再有一份低价配对。

## 3　中点的真接缝换元

取 \(d=R+4\) 步的一个正向槽，\(b(U)=b^{[d]}(U)\) 含首末墙半权。令 \(\Omega\) 为单端的 IA3 面数检验，针对该槽所有允许的 \(Q,n,D'\) 及预置改层同时检查前 \(100D'+20\) 步、时深 \(20D'+20\) 内实际需要的面。只查槽内面，使用原面价整权作上端。所有这些盒均在槽内，候选数 \(k^{O(1)}\)，只需 DX6 的原圆概率 \(O_p(k^{-p})\)。检查的范围事前固定，与 \(c,g\) 无关。

在单端中点 \(U\) 上使用 IS1–2 的正向臂，尺度改为 \(D'\)。令
\[
 \psi(Z)=\frac{\arcsin |Z|}{|Z|}Z\quad (|Z|\le\gamma),\qquad
 \widehat D_l(i)=\eta_l\psi\!\left(\chi(i)U(p,i)\right).
\]
\(\psi(0)=0\)，它在此球上是统一 Lipschitz 的光滑共轭等变映射。这里 \(U(p,i)\) 是 IS2 的平均角。首墙接缝另用 \(\widehat D_l(i)=\log g_i\) 的任一可测主值，故
\[
            |\widehat D_l(i)-\psi(A_i)|\le C h_i
                \qquad(l\text{ 是首墙接缝}).                     \tag{IW5}
\]
小角时 \(\psi(A_i)=\log g_i\) 精确成立。其余活动边和未动边与 IS1 一致。冻结中点速度，用 \(M_z U\) 表所有键按 \(\exp(z\widehat D_l)\) 左乘，\(|z|\le1\)。首墙只改接缝 \(a\mapsto g^z a\)，末墙不改。两种符号均从中点出发。

在 IW1、IW4 及 \(\Omega\) 上有
\[
 \sup_{|z|\le1}\big|(\log b(M_z U))''\big|
                 \le C_{p,C_0'} L\big(\xi+\gamma^2+\delta\big).   \tag{IW6}
\]
以下抽出 IS3、IS5 中需要的小量，避免误用两端估计。设 \(\mathcal S\le C_p\) 是 \(\Omega\) 给的单端面价。

* IS3 第一行的同帽路差由 \(C\gamma^2\mathcal S\) 支付。换帽和根点误差由 \(C\sum_{s\le4D'}\bar M_s+C\gamma^2\mathcal S\) 支付。这里 IA6 只用本槽纯法向面。
* IS3 第二行由 \(C\sum_{s\le4D'}\bar K_s+C\gamma^2\mathcal S\) 支付，因 IS4 是本槽上的确定估计。切向截断区上 \(A=0\)，额外梯度按 \(C\sum_{s\le4D'} (s/n)^2\bar M_s\) 支付。由 IW4，两行均是 \(O_p(\xi+\gamma^2)\)。用 \(\psi\) 后，所有法向、切向协变差只乘固定 Lipschitz 常数。根点误差另付 \(C\mu\)，由 IW5。
* 用 [RB17](../physical-fourpath286/Interpolation.md) 逐面计 \(N_f^2\)。纯法向面另有 \(d\eta\) 截断费用 \(\le C\rho m/(D')^2\le C\,256^2\delta\)。混合面含首墙接缝的差由 \(\rho E+\mu\) 支付，因 \(A\) 来自共轭等变收缩，且 IW5 的误差每点只遇固定张面。其余 \(N_f^2\) 由上面两行给出。对 \(M_f^2 v_f\)，速度只有首墙可能大，额外以 \(v_f\le2\) 和 IW5 付 \(C\mu\)，其它由 \(C\gamma^2\mathcal S\) 支付。首墙半权只减小逐项绝对值上端。合计并用 \(\beta=L\rho\) 即得 IW6。

## 4　实际积分中的两个 Jacobian

固定 \(c,g\) 和首末墙，对内场原键的映射 \(M_z\) 用 \(J_z(U)\) 记其 Jacobian。IW5 的首墙速度固定，不计入内部导数。由 IS15–16 及 \(\psi\) 的光滑界，给任一首末墙，\(M_z\) 都在内场上双射且
\[
               \log J_z(U)\ge -C_{C_0'}\gamma L .                 \tag{IW7}
\]
事实上 IS2 用的平均路只读 \(j>0\) 时键和横键，\(X_a\) 只读固定的过去墙。故按两只首墙值对应比较内场时，不需对 \(g\) 的选法和 \(\log g\) 的分支作导数。映射及逆的可测性也可由压缩迭代得到。取 \(\xi>0\) 先小，再按 IW3、6、7 取 \(\lambda,\gamma,\delta\)，保证在上述好中点上
\[
 \frac{b(U)^2}{b(M_{-1}U)J_{-1}(U)}
                 \le \sqrt k\,b(M_{+1}U) J_{+1}(U).              \tag{IW8}
\]
因对数二阶差分的上端由 IW6 给出，两个 \(-\log J\) 的上端由 IW7 给出，总和可取 \(\le L/2\)。

按 [RB21](../physical-fourpath286/Bridge.md) 的奇偶 \(\sigma\) 和中心校正写实际输入段上的词
\[
 F_\sigma(U_-)=\int_{\rm IW1,\ J_D<\xi,\ \sigma}
        \mathbf1_{\Omega(U)}
          \frac{b(U)}{b(U_-)J_{-1}(U)}\,d\Lambda_c(g),
              \qquad U=M_{-1}^{-1}U_- .                          \tag{IW9}
\]
这里下标 \(-1\) 是换元的参数。\(J_D\) 是第二节的平滑费用，与 \(J_z\) 的 Jacobian 用途不同。若直接表另有读输入 \(a,g\) 的掩膜，照原样乘在积分内。逆映射先恢复首墙 \(a=g a_-\)，然后恢复槽内原键。比值只读所有动键所遇的面，Jacobian 只读定义速度的原路。两者都在给定短带及余量内。

按内场 \(U_-=M_{-1}U\) 换元，\(J_{-1}\) 精确消去，首墙正好左乘一次。故 \(V_{F_\sigma}=L_\sigma V_{\mathbf1_\Omega}\)，\(L_\sigma\) 为保留的校正后首墙操作，\(\|V_{F_0+F_1}\|\le\|B\|^d\)。对总词平方先按总次概率 Cauchy，换回 \(U\) 后只剩一份 \(J_{-1}^{-1}\)，正是 IW8 左边。改用右边、丢去 \(\Omega\) 后再以 \(M_{+1}\) 换元，\(J_{+1}\) 同样消去，首墙为 \(g^2 a_-\)，故
\[
                  \|V_{(F_0+F_1)^2}\|\le \sqrt{k}\,\|B\|^d .     \tag{IW10}
\]
此处 \(B=X_s^{1/k}\) 与 RB21 同义。没有把一般热列二矩当作开核范上端。由 SKT35，\(\Omega\) 失效在 \(L_\sigma\) 右边只付 \(O_p(k^{-p/2})\)。再用 SKT4–5 的原槽平均及两词共同归一，合 IW3 得 WI3。

如 \(D<2^{16}\)，IW1 给 \(\rho m\le 2^{32}\delta\)，仅动首墙接缝就有 \(\sup|(\log b)''|\le C\beta m\) 且 Jacobian 为一。预先缩小 \(\delta\) 也可用 IW8–10。不同盒、深度和这条小 \(D\) 分支在同一槽内以同一总次概率 Cauchy，未用到的步留空。

## 5　适用边界

IW2 的角幅上限是固定小常数。它与 \(E=o(1)\) 单独给出的结论有别。例如 [RB19 后的逐点中心反查](../physical-fourpath286/Bridge.md) 允许 \(E=o(1)\) 而根角为 \(\pi\)。当 \(\rho\) 有正下端，IW1 的 \(\mu\) 不能为它自动支付。整片弥散场也不满足本页使用的 \(n^2D^2=O(L)\) 单端面数预算。这两项限制仍在。
