# 单臂试核只用真实绝对比的一阶矩

沿 [P1–2](Cross.md) 和 [CF7、20](Transfer.md)，\(B,C\) 是负、正两端，\(Z=(c,s,t)\)，\(b\) 为截断。可在其他任何 CF7 型表上用第一节。\(\mathcal S\) 表示给指定条件后的联合重抽交换均值，第二份仍由未筛选原律生成。

## 1　保留一端真实信息

按负半壁 \((c,s)\) 预选任意正长整步子段 \(I\) 及任意实秩 \(\le R\) 的有符号试核 \(D_I\)。用实得段端 \(u,v\) 定义
\[
 Y_s=|D_I(u,v)|/K_I(u,v),\qquad m_s=E_\mu(Y_s\mid c,s),\qquad
 T_s=Y_s/m_s,\qquad J_s=[-\log T_s]_0^b .                        \tag{R1}
\]
先取 \(0<m_s<\infty\) 和有界可测因子，\(T_s=0\) 时费用取 \(b\)。整段若选零核，直接付 \(b\) 即可。则
\[
 \boxed{\quad \mathcal S(A:BC\mid Z)\le \mathcal S(A:C\mid Z)+\log R+E_\mu J_s+7 .\quad}  \tag{R2}
\]
允许按全部 \(Z\) 选段和试核，此时将 R1 的条件也换成 \(Z\)。若按 \((C,Z)\) 选取，可把 R1 归一改用 \((C,Z)\)，R2 常数减一。后一版不再只读半侧壁。\(m_s\) 只含一次绝对值，稀有样本无需二次加权。

**证明。** 给 \((C,Z)\) 后，将 \((A,u)\) 合并为左端 \(L\)，\((v,B)\) 为右端 \(R'\)，同一段端重合时只读一次。两端外权只依赖 \(B,C\)，另一臂只依赖 \(A,C\)。由 CF7，\(p(L,R'\mid C,Z)=F(L)K_I(u,v)G(R')\)。将 \(K_I\) 换成 \(D_I\) 的有符号核 \(Q\) 的秩至多 \(R\)，且 \(|Q|=pY_s\)。记 \(m=E(Y_s\mid C,Z)\)，\(p_1,p_2\) 是 \(|Q|/m\) 的两边缘。零质量的条件下 \(J_s=b\) 已付。

\(Q/(m\sqrt{p_1p_2})\) 的算子范数不超过一，由 \(|Q|/m\) 下 Cauchy 即得。奇异分解将每只奇异值开方平分给两端，得
\[
 |Q|\le m\sqrt{p_1\sum_j\sigma_j|u_j|^2}\sqrt{p_2\sum_j\sigma_j|v_j|^2}
 \le m R q_1(L)q_2(R') .                                          \tag{R3}
\]
末式各根号按积分归一为概率密度 \(q_1,q_2\)，各积分由 Cauchy 至多 \(\sqrt{\sum\sigma_j}\le\sqrt R\)。这一步用有符号核的秩，未将 \(|D_I|\) 认作低秩。把 \(q_1,q_2\) 推到 \(A,B\)，仍记 \(q_A,q_B\)。令 \(\bar Y=E(Y_s\mid A,B,C,Z)\)。边缘化 R3 得
\[
 i(A:B\mid C,Z)\le \log R-\log T_s +\log\frac m{m_s}+\log\frac{Y_s}{\bar Y}
 +\log\frac{q_A}{p(A\mid C,Z)}+\log\frac{q_B}{p(B\mid C,Z)}.        \tag{R4}
\]
在 \(Y_s>0\) 上取式，零处按截断。后四个比值的原均值各至多一，故四个对数的正部均值各至多一。加 \(i(A:C\mid Z)\)，作正截断并用 [SR14 后的重抽界](../physical-relay290/Grid.md) 加三，得到 R2。若为整臂，\(Y_s=\bar Y\) 还可再减一。无截断时，非退化且对数可积即得 \(I(A:BC\mid Z)\le I(A:C\mid Z)+\log R-E\log T_s\)，四项分别用 Jensen。

## 2　两端都用同一份半壁试验

在反射后的另一侧按相同规则取 \(T_t\)。令
\[
 \Psi(c)=E_\mu(T_sT_t\mid c)=E_{A,E\mid c}\big[ E(T_s\mid A,E,c)^2\big]\ge1 .       \tag{R5}
\]
第二式只用 [P1](Cross.md) 的两半独立同律，\(E=(F,D)\) 的两墙约定不变。\(\Psi-1\) 恰为给定两墙后单臂条件均值的方差，不需要 \(T_s\) 自身的二阶矩。有限时有
\[
 \boxed{\quad \mathcal S(A:BC\mid Z)\le2\log R+2E_\mu J_s+E_\mu\min(b,\log\Psi(c))+4 .\quad}       \tag{R6}
\]
在给 \(Z\) 的两臂展开式中，中央组为 \(A\) 及两段近端，对手组为 \((B,C)\) 及两段远端。把两段分别换成 \(D_I/m_s,D_{I'}/m_t\)，新有符号核秩至多 \(R^2\)，绝对值等于原律乘 \(T_sT_t\)。R3–4 中把 \(m\) 换成 \(E(T_sT_t\mid Z)\)，\(m_s\) 换成 \(\Psi(c)\)，\(T_s\) 的位置换成 \(T_sT_t/\Psi(c)\)。四个指数尾保持。取截断次可加再用反射即得。也可逐份侧壁直接保留 \([\log E(T_sT_t\mid Z)]_0^b\)，余量减一。

**接回原场。** 由 [CF2、5](Rectangle.md)，在其余量为 \(o(b)\) 的一只固定矩形上，若 \(s_2\ge\epsilon b-o(b)\)，则 R2 的单端费用、\(\log R\) 和 \(E J_s\) 之和至少 \(\epsilon b/6-o(b)\)，R6 的三项同样成立。反向只要一边条件单端小并有 \(\log R=o(b)\)、\(J_s=o_{\Pr}(b)\)，R2 即够。若改用 R6，单端小可换成 \(\log\Psi(c)=o_{\Pr}(b)\)。均未用 Perron 根。核、段和规则只依赖事前允许的记录，归一照用真律。原史和未证部分沿 [P13 后](Cross.md)。
