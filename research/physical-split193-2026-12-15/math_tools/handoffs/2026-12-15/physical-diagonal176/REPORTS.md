# 同一圈的短带记录，允许整带和另附的号

2026-12-17，XD14–29。沿 [XD1–13](CUTS.md)。本页只有静态原律，也可给它附上与之耦合的任意有限字母。证明的主要困难在于 \(r\asymp\ell^{4/3}\) 时 B17 的独立乘积费用无法使用。下面在算子范数内算指数矩，错误单片只付平均比例。所有联合事件仍取真路径积分。

## 1　一个短带的中心律与倾斜

给两个概率律 \(P_1,P_2\)，在任一共同支配测度下记密度 \(p,q\)，零分母处填零。采用
\[
 \begin{split}
 h^2(P_1,P_2)&=\int(\sqrt p-\sqrt q)^2,\qquad
 D(P_1,P_2)=\int (p-q)^2/(p+q),\\
 {\rm TV}(P_1,P_2)^2&\le h^2(P_1,P_2)\le D(P_1,P_2)\le 2h^2(P_1,P_2).
 \end{split}\tag{XD14}
\]
这里 \(h\) 是距离，和 S7 的平方 Hellinger 定义差因子二。第一步用开根后 Cauchy。其余逐点比较。\(|f|\le1\) 的测试 \(f=(p-q)/(p+q)\) 满足 \((P_1-P_2)f=D(P_1,P_2)\)，两律下的二阶矩之和也是 \(D\)。

先取 \(d\in{\mathscr N}\)，\(Y\) 的原边两端均在 \(|t_d|\le w\)。令
\[
 n_b=8\lfloor L/(32r)\rfloor,\quad b=n_b/L,\quad
 \ell\le r\le c_0\ell^{4/3},\quad
 w\le L/(64r),\quad
 \tau_i=(i-\tfrac12)n_b\,d/|d|^2,\quad Y_i=Y\circ\tau_i ,
 \quad 1\le i\le r .
 \tag{XD15}
\]
\(r\) 为整数，平移按把读取位置加上该格向量的约定。可取 \(1/8\le rb\le1/4\)。各 \(\tau_i\in G\)，报告落在第 \(i\) 个长度 \(b\) 的开弧内，端切口距报告有正格余量。下文将中心搬至零点时可多留两格厚度。

在无缝圆，令 \(W_b(dy)\) 为保留中间这份报告的正原桥测度核，积分正好是 \(W_b\)。给 \(j\in\Gamma\)，用 XD12–13 置
\[
 T_j(dy)=\kappa_j^{-1}S_j W_b(dy)S_j,\quad
 T_j=\int T_j(dy),\qquad
       \zeta_j(dy)=\langle u_j,T_j(dy)u_j\rangle .
 \tag{XD16}
\]
\(\zeta_j\) 是概率律，\(T_j\) 自伴正收缩，\(T_j u_j=u_j\)，其余根至多 \(1/2\)。单个 \(T_j(dy)\) 只用逐点非负，它可以不自伴。其余号任定 \(\zeta_j\)。记 \(g=f-\zeta_j f,\ |f|\le1,\ m_j(f)=\zeta_j(g^2)\)。对 \(|\theta|\le1/64\)，有
\[
 \boxed{\qquad \left\|\int e^{\theta g(y)}T_j(dy)\right\|
                        \le \exp(17\theta^2 m_j(f)).\qquad}
 \tag{XD17}
\]

证明令 \(B=\int(e^{\theta g}-1)T_j(dy)\)，\(m=m_j(f)\)。由 \(|g|\le2\) 和 Taylor 余项，得
\[
 \|B\|\le4|\theta|,\quad |\langle u_j,Bu_j\rangle|\le\theta^2m,\quad
                \|B u_j\|,\ \|B^*u_j\|\le2|\theta|\sqrt m .
 \tag{XD18}
\]
例如以 \(u_j(x)T_j(dy;x,x')u_j(x')\) 作概率，两个端点边缘均为 \(u_j^2\)。测试 \(B u_j\) 时在第一端乘单位向量除 \(u_j\)，二阶矩至多一。遇零行用 \(T_j u_j=u_j\) 和逐点正性去掉。换端同理。算子范数用逐点支配并将两端向量取绝对值即可。将两个单位测试向量投到 \(u_j^\perp\) 后的长度记为 \(z,w'\)，主系数绝对值之积最多 \(1-(z^2+w'^2)/2\)。于是双线性型的绝对值至多
\[
 1-\tfrac12(z^2+w'^2)+\theta^2m+
 2|\theta|\sqrt m(z+w')+\tfrac9{16}zw'\le 1+17\theta^2m .
 \tag{XD19}
\]
末步用 \(2a z\le z^2/8+8a^2\) 两次。这个计算保住了测试方差，后文用它估计 \(h^2\)。

## 2　只在原积分里压低错片的权

记无缝圆第 \(ib\) 处完整切片为 \(Z_{ib}\)，\(G_j^0\) 是 \(Z_0,Z_{rb}\) 均在 \(\Omega_j\) 的事件，
\(N_j=\sum_{i=1}^{r-1}{\bf1}_{Z_{ib}\notin\Omega_j}\)，\(a=1/64\)。对任意 \(j\in\Gamma\) 和上述 \(f\)，置
\[
 S_{jf}=\sum_{i=1}^r[f(Y_i)-\zeta_j f].
\]
按真迹有
\[
 E_{\rm free}[{\bf1}_{G_j^0} a^{N_j}
      \exp\{\theta S_{jf}-17r\theta^2m_j(f)\}]
    \le {e^{c_d rb}\over X_d}\,{\rm Tr}(R_j W_{1-rb}R_j).
 \tag{XD20}
\]
因为中间连续的两份 \(S_j\) 相乘恰给 \(R_j+a(I-R_j)\)，两端 \(R_j S_j=R_j\)。余弧用迹范数，余下 \(r\) 个因子按 XD17 分别付算子范数和 \(\kappa_j\)。右端按全部好号求和至多常数，因 \(1-rb\ge3/4\) 和 XD7。未对插入报告后的短弧求迹。

把实际 \(J=J_d,Y_1,\ldots,Y_r\) 与一份无缝圆耦合。普通方向两者可直接相同。斜向把 \(-1/8,1/8\) 两片及全部报告留在同一提升内，余下固定正隙用 XD8，改众数另付 \(O(1/X)\)。故除了 \(O(1/X)\) 的概率，两份报告序列完全相同，且 \(J=\widetilde A\)。可先耦合这份数据，再分别补其余资料，允许实际端另有任意随机变量。令 \(G_*\) 为耦合成功、\(J\in\Gamma\) 且 \(G_J^0\) 成立的事件。由 XD11、13，
\[
           \Pr(G_*^c)+r^{-1}E[{\bf1}_{G_*}N_J]\le C\ell^{-4/3}.
 \tag{XD21}
\]
这一项用每张单片的边缘，不对 \(r\) 次成功取交。若预先要求所有片都判断正确，会损失这一阶。

让 \(Z\) 为任意附加有限字母，\(q_{jz}=\Pr(Z=z\mid J=j)\)，给每一格预选一项 \(|f_{jz}|\le1\) 的报告测试。沿原耦合，
\[
 E\left[{\bf1}_{G_*}q_{JZ}
       e^{\theta S_{J f_{JZ}}-17r\theta^2m_J(f_{JZ})} a^{N_J}\right]\le C .
 \tag{XD22}
\]
逐 \(j,z\) 展开，丢掉 \(\{J=j,Z=z\}\) 和耦合成功条件的指标，只在无缝积分留 \(G_j^0\)。测试在各行已固定，故 XD20 右端对 \(z\) 共用，再以 \(\sum_z q_{jz}=1\) 合并。取 \(\log x\le x\) 并用 XD21 补全平均。任意固定 \(0<\theta\le 1/64\) 都得到
\[
 \boxed{\quad
 E\!\left[r^{-1}\sum_i f_{JZ}(Y_i)-\zeta_J f_{JZ}\right]
 \le17\theta\,E m_J(f_{JZ})
       +{C\over\theta}\left[\ell^{-4/3}+
                            {1+H(Z\mid J)\over r}\right].
 \quad}\tag{XD23}
\]
\(-\log q_{JZ}\) 只在实际样本取值，熵用自然对数。此处不要求 \(Z\) 平移稳定。

## 3　两种使用方式

**另给所有几何号。** 设 \(Z\) 随同原场及任何附加量一起平移时联合律不变，记
\[
 \epsilon_Z=\sup_{\tau\in G}\Pr(Z\ne Z\circ\tau),\quad
 \nu^Y_{jz}={\cal L}(Y\mid J=j,Z=z),\quad
 \epsilon(r,Z)=\ell^{-4/3}+(1+H(Z\mid J))/r+\epsilon_Z .
\]
在 XD23 用 \(f_{jz}=(d\nu^Y_{jz}-d\zeta_j)/(d\nu^Y_{jz}+d\zeta_j)\)。把 \(Y_i\) 改回 \(Y\) 时同时反移 \(J,Z\)，错率至多 \(C/X+\epsilon_Z\)。于是左边等于 \(E D(\nu^Y_{JZ},\zeta_J)\) 到该阶误差，右边的 \(m_J\) 至多同一 \(D\)。取 \(\theta=1/64\)，消去 \(17/64\) 后
\[
 E h^2(\nu^Y_{JZ},\zeta_J)\le C\epsilon(r,Z),\qquad
 E h^2(\mu^Y_{d,J},\zeta_J)\le C(\ell^{-4/3}+1/r).
 \tag{XD24}
\]
后式直接取空 \(Z\)。所以
\[
 \boxed{\qquad E h^2(\nu^Y_{JZ},\mu^Y_{d,J})\le C\epsilon(r,Z).\qquad}
 \tag{XD25}
\]
甚至 \(Y\) 可为这条窄带的全部原边。取任意固定多个辅助时刻、每时刻全部十六个硬号组成 \(Z\)，XD9 与辅助半群的平移对易给 \(\epsilon_Z=O(1/X)\)，且 \(H(Z\mid J)=O(\ell)\)。取 \(r=\lfloor c_0\ell^{4/3}\rfloor\)，上端 \(O(\ell^{-1/3})\)。只有 \(h^2\)、TV 平方的结论，不能乘上增长的字母数后宣称 KL 趋零。

**用 \(r\) 份报告估计整行条件律。** 给 \(\mathcal Y=(Y_1,\ldots,Y_r)\)，令 \(J'\) 按给 \(\mathcal Y\) 后的 \(J\) 后验独立重抽。它只用于条件方差恒等式。在 XD23 取 \(Z=J'\)，
\(f_{jk}=(d\zeta_k-d\zeta_j)/(d\zeta_k+d\zeta_j)\)。给 \(\mathcal Y\) 后两号可交换，测试交换变号，故
\[
 E f_{JJ'}(Y_i)=0,\qquad
 -E\zeta_J f_{JJ'}=\tfrac12 E D(\zeta_J,\zeta_{J'}),\qquad
 E m_J(f_{JJ'})\le E D(\zeta_J,\zeta_{J'}).
 \tag{XD26}
\]
将 \(17/64<1/2\) 消去，再用 XD24 和 \(J'\) 的边缘，得
\[
 \boxed{\quad
 E h^2(\mu^Y_{d,J},\mu^Y_{d,J'})
       \le C[\ell^{-4/3}+(1+H(J'\mid J))/r]
       \le C\ell/r .
 \quad}\tag{XD27}
\]
若 \(m=\mathcal L_\rho(Y)\)，记 \(v_j=\sqrt{d\mu^Y_{d,j}/dm}\) 为单位向量，零质量行可用常数一。只需其至多 \(M_d\) 维的线性张成。令 \(\Pi_{\mathcal Y}\) 为条件期望，则
\[
           E\|v_J-\Pi_{\mathcal Y} v_J\|^2
                  =\tfrac12 E h^2(\mu^Y_{d,J},\mu^Y_{d,J'}).
 \tag{XD28}
\]
因此只须一份向量估计，无须把每行动态误差逐项相加。XD27 用的是 \(H(J'\mid J)\)。若报告为含本号与另一均匀异号的无序对，给报告后只剩 \(\log 2\) 的熵，给本号后重抽号的熵却为 \(\log 2+\tfrac12\log(M_d-1)\)。这里估计有限族中的一行，并未用经验原子测度逼近连续原边密度。

## 4　各格可各选中心位置

若 \(B=(J,Z)\) 对 \(G\) 的平移误率上端为 \(e\)，则
\[
 \sum_b\sup_{\tau\in G}\Pr(B=b,B\circ\tau\ne b)\le 2e .
 \tag{XD29}
\]
左边每项是同一个原子指标与其平移的 \(L^1\) 距离一半。中间插入均匀平移，三角后两项的平均相同，再按原子求和。固定 \(b,\tau\)，乘 \(p_b\) 后，给 \(B=b\) 的任意原场记录在平移前后的 TV 至多这一项，因联合原律平移不变。于是 XD25 左边可改成**先给 \(j,z\) 再对所有单条窄带的位置及全部报告取上确界**。具体将中心移至距零最多一格的余类，使用宽 \(w+2\) 的同一整带再取边缘。两次换位置由 \(h^2\le2{\rm TV}\) 与 XD29 支付。只须 XD15 余量按 \(w+2\) 计算。这里是对各格真实条件律的距离取上确界，未把读后挑的事件当成事前指定报告的边缘。
