# 全参数对径墙总变差的改进

[平方根率](Zero.md) 的逐记录估计可直接改进 [C15](Quantitative.md) 的整段误差。记号换回该页的 \(a,b\)，令
\[
 r=(a+b)/2,\qquad H=m(a-b),\qquad
 \rho=\frac{K(r)}{\sqrt{K(a)K(b)}}\le1 .
\]
则对任意 \(|a|,|b|\le L/4\)，按同一原上极限，
\[
 \boxed{\quad
 \left|\|P_a-P_b\|_{\rm TV}-\|p_a-p_b\|_{\rm TV}\right|
 \le C\rho\,\min\{1,|H|/\sqrt N\}
 = C\rho\,\min\{1,|a-b|\sqrt{m/L}\}.
 \quad}                                                         \tag{S15}
\]
更一般地，对任意 \(\ell,k\ge0\)，把两只 TV 换成两边的带权重叠 \(\int\min(\ell\,dP_a,k\,dP_b)\)、\(\int\min(\ell\,dp_a,k\,dp_b)\)，右端乘 \(\sqrt{\ell k}\) 即可。此式也控制同一两点实验的任意先验最小判错率。

权重为零时显然，以下取正。半长先选整步使 \(a,b,r\) 同时对齐。若给定两端步数之和为奇，可调整一端一步，因原限序下两只相邻正半长核的归一二范差趋零，任一给定固定权重的 TV 差随之趋零。谱端同理由指数矩。记
\[
 w=\frac{H}{2\sqrt N},\quad
 c=\log\frac{\ell K(b)}{kK(a)},\quad \Psi(y)=e^{-|y|/2}.
\]
在中心 \(r\) 使用 S2–7 的 \(g,h,B,\kappa,d\)。由 \(\min(s,t)=\sqrt{st}\,\Psi(\log(s/t))\)，两种重叠除以 \(\sqrt{\ell k}\rho\) 后精确等于
\[
 E_{P_r}\!\left[h(w)\Psi\!\left(c+2\log\frac{g(w)}{g(-w)}\right)\right],
 \qquad E_{p_r}\Psi(c+H z).                                      \tag{S16}
\]
两端都不超过一，因 \(h(w)\ge0,\ E_{P_r}h(w)=1\)。故只需处理 \(|w|\le1/2\)。

S3 及 \(h-1\) 的二阶零点给 \(E|h(w)-1|\le Cw^2\)，可在第一式去掉 \(h\)。再由 \(E B^2\le C\)，去掉 \(|w| B>\epsilon_0\) 付 \(Cw^2\)，其中 \(\epsilon_0\) 是固定的小常数。余下用 S7 第一式、\(q(0)=1,q'(0)=0\) 和 Cauchy 界有 \(|q(\pm w)-1|\le C B^2w^2\le1/2\)，从而
\[
 \left|2\log\frac{g(w)}{g(-w)}-H d\right|
       \le C B^2 w^2,\qquad 4\kappa w=H d .
\]
因此第一式与 \(E_{P_r}\Psi(c+Hd)\) 之差至多 \(Cw^2\)。用 \(\Psi\) 的 \(1/2\)-Lipschitz 性和 S1 即得 S15。常数与权重比、中心位置和两端间距无关。只在真实两端用正性，辅助盘上 \(g\) 不需无零。

S15 的阈值读法也可落在实际记录。取判决 \(\mathbf1_{\{c+H d\ge0\}}\) 选择第一律。对 \(\ell P_a,kP_b\) 的超额判错费为在与最大似然判决相反的记录上积分 \(|\ell\,dP_a-k\,dP_b|\)。S16 的好记录上，这部分至多 \(C\sqrt{\ell k}\rho\,H^2/N\)，因为符号相反时真实对数比至多 \(C B^2w^2\)，且 \(h(w)\) 有界。**坏记录的两端似然比未受同一上界控制**。不据此断言固定阈值读法在整段都达到该误差。固定紧位移下，可另用 [S12](Local.md) 近似两个归一密度。
