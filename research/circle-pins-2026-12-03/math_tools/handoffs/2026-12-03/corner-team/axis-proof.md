# 生产点第一根空间轴的分母能补回多少

固定普通各向同性四维 SU(2) Wilson 格，\(\beta=2.299188\)。对[第 265 阶段](../../../../scalar/mixed_paired_spatial_resumed_checkpoint.md)的同一批 24 个外根，原六步热概率的首态工作下端仅为 \(a=0.4314172\)。本页不把其他测量的工作端点并入这个事件。

**在下述指定比较中，最有利的整数伸长为 \(12\to24\)。** 只用 \(a\) 下估第一轴分子，以换轴后的二阶纯度上端 \(U\) 控制其分母，其余两轴沿用原普通谱界，最后接 \(p_\star=0.9382\) 的[变长扩盒](../adaptive-seed/GROWTH.md)。精确分界为 \(0.19283927<U_\star<0.19283929\)。若同一事件能证 \(U\le0.1928\)，这条路线就足够。任何只保留碰撞纯度的端面分箱，秩不超过 49 时均不够。**没有测得所需的 \(U\)。** 这项最优性限于上述分开估计，保留更高矩、各扇区实际幂和、后两轴分母或另改目标时须重算。

## 1. 实际换轴几何

记 \(Z(t;X,Y,Z)\) 为普通热迹。为避免下标混淆，将长短两条时间写成 \(n,L\)，待长轴的初长也是 \(L\)，另两条空间边记作 \(C_1,C_2\)。固定这两条边的情况下，沿待长轴定义
\[
 w_i=\lambda_i(T_{L,C_1,C_2})^n/Z(n;L,C_1,C_2),\qquad
 z_i=\lambda_i(T_{n,C_1,C_2})^L/Z(L;n,C_1,C_2).
\]
两归一分母由整数轴置换相等。以 \(M_q(v)=\sum_i v_i^q\)，\(s=L/n,\ b=M/L\)，有
\[
 Q_s^{\rm new}=\frac{M_{sb}(w)}{M_b(z)^s},\qquad
 Q_s^{\rm old}=M_s(w). \tag{1}
\]
式 (1) 对同一旧几何和任意整数 \(M\ge L\) 成立。因普通新矩至多一，取 \(sb\) 次根再送 \(M\to\infty\)，得
\[
                    z_{\max}\ge w_{\max}. \tag{2}
\]
这个约束不要求两轴有任何共同的中心标签。

| 所用旧盒与传播方向 | 真正的二阶矩 | 可用情况 |
|---|---|---|
| 原短时间 6，空间 \(12^3\) | \(Z(12;12,12,12)/Z(6;12,12,12)^2\) | 第 265 阶段在此盒控制首态 |
| 保持短时间 6，沿空间轴 12 传播 | \(p_A=Z(24;6,12,12)/Z(12;6,12,12)^2\) | 本页第一轴分母，\(b=2\) 时正好出现 |
| 先把短时间换为 \(n_{12}=7\)，再沿 12 传播 | \(Z(24;7,12,12)/Z(12;7,12,12)^2\) | 旧六步锚片不属于这张盒 |
| [同裸耦合旧六格档案](../../../../scalar/mixed_paired_half_box.md) | \(Z(6;6,6,6)/Z(3;6,6,6)^2\) 及 \(Z(12;6,6,6)/Z(6;6,6,6)^2\) | 两个截面均为 \(6^3\)，均不等于 \(p_A\) |
| [较细格](../../../../scalar/mixed_paired_spatial_purity_observations.md) \(24^3\times12\) | \(\beta=2.510363\) 的普通矩 | 裸耦合也改变 |

原锚片无中心电通量投影。Gauss 投影始终保留。原时间的三位中心中性投影在换轴后会含磁背景，不能把中性纯度代入 (1)。同一张含两传播轴的单面扭转有[共同一位边际](../../../../scalar/mixed_paired_shape_bootstrap.md)，其他标签需要各自的证据。下文八个标签的秩界仅针对将它们压成一个碰撞纯度上端的做法。

## 2. 分母的谱界和本次可保证的输入

由[原前缀亲和度](../../../../scalar/mixed_paired_spatial_affinity.md)及[首态不等式](../adaptive-seed/GROWTH.md)，\(w_{\max}\ge1-C\)。旧单弦上端乘 3457 为 \(0.56858271188393\)，下舍入取 \(a=0.4314172\)。故
\[
 M_{2b}(w)\ge a^{2b},\qquad p_A=M_2(z)\ge a^2=0.18612080045584 .
\]
仅给首态下界时，上式第一项不能按单个尾态代替全部尾项。把 \(1-a\) 均分成越来越多态即逼近此下端。

若另知 \(p_A\le U<a\)，则 \(1<b<2\) 时剥去首态有
\[
 M_b(z)\le a^b+(1-a)^{2-b}(U-a^2)^{b-1}. \tag{3}
\]
确实，固定 \(v=z_{\max}\)，对尾部在一、二阶之间插值得 \(v^b+(1-v)^{2-b}(U-v^2)^{b-1}\)。设 \(h=(U-v^2)/(1-v),\ y=v/h\ge1\)。该式对 \(v\) 的导数除以 \(h^{b-1}\) 为 \(b y^{b-1}-2(b-1)y+b-2\)，在 \(y=1\) 为零，之后递减。用 (2) 得 (3)。它可与单独的 \(U^{b-1}\) 取小者。若 \(b\ge2\)，则
\[
                        M_b(z)\le U^{b/2}. \tag{4}
\]
对固定 \(U>a^2\)，以一项趋于 \(\sqrt U\)、其余质量均匀散到越来越多项，可从下逼近 (4)。以下最优性甚至允许 \(1<b<2\) 时用给定 \(p_A\le U,\ z_{\max}\ge a\) 的真实最优上端。

## 3. 唯一最优的整数倍率

固定 \(n=6,L=12\)，第一轴用上述分子下端、分母上端，后两轴及最后冷却使用[原二态比较](../../../../scalar/mixed_paired_renyi_aspect.md)。记
\[
 r(p)=\frac{1-\sqrt{2p-1}}{1+\sqrt{2p-1}},\qquad
 F_q(r)=\frac{1+r^q}{(1+r)^q},\qquad
 D_b(p)=F_{2b}(r(p)).
\]
若第一轴保证 \(p_1>1/2\)，后两轴冷却前的保证值为 \(D_b(D_b(p_1))\)，每步必须留在二态支上。因为 \(D_b(p)\le p^b\)，它至多为 \(p_1^{b^2}\)。要在边长 \(M=12b\) 上经时间冷却接入 \(p_\star=0.9382\)，所需的冷却前值为
\[
 S(b)=F_2(r(p_\star)^{1/b}).
\]
当 \(M\) 为奇数，\(M/2\) 在此仅作为同一正转移的谱幂记账，随即在同一空间换入整数 \(n_M,M\)。不在半整数格上做轴交换。比较目标始终为相同的 \(y_\star=-2\log r(p_\star)\)，未逐个新边长另行优化后续门槛。

**边长 24。** 此时 \(b=2\)，第一轴保证 \(p_1=a^4/U^2\)，而 \(D_2(p)=p^2-(1-p)^2/2\)。所以
\[
 T_\star=\sqrt{2\sqrt{2(1+S(2))}}-1,\qquad
 U_\star=\frac{a^2}{\sqrt{T_\star}},\qquad
 0.93153423<T_\star<0.93153424 .
\]
只要 \(U\le U_\star\) 即可。取 \(U=0.1928\)，两次普通扩轴后记 \(f=D_2(D_2(a^4/U^2))\)。冷却保证
\[
 1-\frac{(1-f)^2}{2f^2}>0.9390739.
\]
从 \(24^3\) 的 \(0.9382\) 接原递推，复算 1464 次轴伸长至 512，格单位质量率下端为 \(0.0039605880\)。这是条件值。

**边长 13 至 23。** 即使给 \(U=U_\star\)，以下 50 态分布仍在分母上端的允许集中，
\[
 z=(a,(1-a)/49,\ldots,(1-a)/49),\qquad M_2(z)<0.1927186 .
\]
令 \(d=(1-a)/(49a)\)。因此冷却前保证值不超过
\[
 \exp[-2b^2\log(1+49d^b)].
\]
这个上界在 \(1\le b\le23/12\) 的最大值取在端点。确实，\(b^2\log(1+49d^b)\) 的对数导数为 \(2/b+(\log d)x/[(1+x)\log(1+x)]\)，\(x=49d^b\)，随 \(b\) 下降。两个端点的原上界分别为 \(a^2\) 和小于 \(0.70904\)，而 \(S(b)\ge S(23/12)>0.75308\)。故都不够。

**边长至少 25。** 由 (4) 的锐性，冷却前保证值至多为 \((a^2/U)^{b^3}\)。必要条件为 \(U\le a^2 S(b)^{-1/b^3}\)。右端在 \(b\ge25/12\) 递减。写 \(u=-\log r(p_\star)/b<3\)，\(H(u)=-\log F_2(e^{-u})\)。由 \(\log(1+r)\ge r/(1+r)\)、\(\log(1+r^2)\le r^2\) 可得 \(-H'(u)\le H(u)\)。因此
\[
 \frac{d}{db}\frac{H(u)}{b^3}=\frac{-uH'(u)-3H(u)}{b^4}<0.
\]
代 \(25/12\) 得 \(U<0.19278704<U_\star\)。这证明给定比较和目标下整数 \(M=24\) 唯一最优。对 \(U>U_\star\) 的排除用的是分母上端随允许集扩大而不降。

## 4. 只读碰撞时至少需要 50 个有效方向

用换轴的实半圆核 \(K=T_{6,12,12}^{6}/\sqrt{Z(12;6,12,12)}\)，故 \(K^2\) 的谱为 \(z\)。取切面分箱投影 \(P_i\)，令 \(B_{ij}=\|P_i K P_j\|_{\rm HS}\)。则 \(\operatorname{tr}BB^*=1\)。逐块使用算子范数不超过 Hilbert–Schmidt 范数，得到 \(\|K\|_{\rm op}\le\|B\|_{\rm op}\)。对四块循环迹使用 Hölder 得 \(p_A\le U_B=\operatorname{tr}(BB^*)^2\)，这里 \(U_B\) 表示 \(\operatorname{tr}[(BB^*)^2]\)。所以 \(BB^*\) 的最大特征值至少为 \(a\)。

若 \(r=\operatorname{rank}B\ge3\)，用凸性对其余至多 \(r-1\) 个特征值平均，
\[
              U_B\ge a^2+\frac{(1-a)^2}{r-1}.
\]
若 \(r\le2\)，直接有 \(U_B\ge1/2\)。相同结论适用于真实扇区权的碰撞和，因为首态所在扇区质量至少为 \(a\)。计算得

| 有效方向数 | 碰撞上端本身的最小可能值 |
|---:|---:|
| 8 | \(>0.2323045\) |
| 49 | \(>0.1928559\) |
| 50 | \(0.1927184\) 至 \(0.1927186\) |

因此 50 是容量必要条件，不能由 50 个格子就断言通过。若直接使用各扇区更高幂或改良首态下端，此处对单个碰撞矩的障碍不再直接适用。

## 5. 为何不能用六格普通纯度补这个分母

下面只是轴置换与正迹能否推出比较的反例，未构造 Wilson 反例。甚至同时给出两个普通六步纯度，几何关系也不足以迫使换轴分母离开一。令四条整数周期为 \(l_i\)，\(V=\prod_i l_i,\ V_0=6^4\)，取
\[
 Z_N(\boldsymbol l)=
 \prod_{i=0}^3 (1+N u_N^{l_i})^{V/l_i}
 \left(1+N v_N^{V/V_0}\right),\qquad 0<u_N,v_N<1.
\]
任取一根轴作时间，其他三项的乘积是某个正数的时间次幂。本轴的因子是单链 \(1+Nu_N^t\) 的整数个张量积，最后因子也是正迹。故每根轴都有真转移谱，四轴置换不变。

固定目标 \(0<P<p^{1/8}<1\)。令 \(Nu_N^6\to x\)、\(Nv_N\to y\)，则
\[
 p_6(12^3)\to (1+x)^{-3456}=p,\qquad
 p_6(6^3)\to (1+x)^{-432}(1+y)^{-2}=P.
\]
这两式分别决定正的 \(x,y\)。若要求每个足够大 \(N\) 都精确命中两数，令 \(u_N^6=x_N/N,\ v_N=y_N/N\)。两矩为 \(x_N,y_N,1/N\) 的光滑函数，极限的二乘二 Jacobian 为对角非零的下三角阵，隐函数定理给出 \(x_N\to x,y_N\to y\)。但在截面 \(6,12,12\) 上沿 12 步传播时，单链的总激发赔率为 \(Nu_N^{12}\to0\)，体积项为 \(Nv_N^8\to0\)，故 \(p_A\to1\)。在截面 \(7,12,12\) 上体积项更小，同样趋一。这只排除从这两个六步原矩单独得到非平凡统一分母上端，未对其他三步矩或局域作用作不可能性结论。

## 6. 同一批外根能读出的旋转切面

[原始锚片](../../../../scalar/mixed_paired_fixed_anchor_probe_data/design.md)每根有两份普通圆，各保存原时间 1 和 4 的全部空间链接。换出空间轴 \(i\) 后，其余两方向 \(j,k\) 的方环完全落在旋转切面上。取半迹大于 \(0.6\) 为 \(+1\)，否则为 \(-1\)，在 \(i\) 向相隔六格的两切面记为 \(X,Y\)。用两份圆的
\[
 D=(X_0-X_1)(Y_0-Y_1)/2
\]
估计同圆与独立圆得分差 \(d\)。每根内平均三个轴、两原时间及全部平移，误差单位始终是整根。由[两片得分不等式](../../../../scalar/mixed_paired_spatial_purity_observations.md)，每个二值得分的两律二阶矩之和为 2，故 \(1-p_A\ge d^2/4\ge 0.01d-0.0001=:\omega\)。各平移的平均可由凸性传递。

为避免把两个不同统计上端拼成一个事件，直接在同根形成一项 \(J=C-0.49\omega\)。若总体 \(J\le0.017\)，则 \(1-C\ge0.932^{1/4}\sqrt{1-\omega}\)（\(\omega\ge0\) 时取平方根切线，\(\omega<0\) 时直接用 \(p_A\le1\) 即可）。于是第一轴保证至少 \(0.932>T_\star\)。这里 \(C\) 用原八库同根上估量，继续依赖原条件链的平衡和估计前提。

| 整根读数 | 均值 | 标准误 | 单侧工作上端 |
|---|---:|---:|---:|
| \(D\) | −0.00226659 | 0.00271429 | 不另使用 |
| 原总量 \(C\) 的上估量 | 0.14660274 | 0.24621447 | 0.56858271 |
| 同根合成 \(J\) 的上估量 | 0.14666285 | 0.24621439 | 0.56864268 |

最后一行距充分阈值仍很远。该读法是回溯诊断，使用 23 自由度单侧 95% Student 倍数，不具有新的预注册覆盖保证。没有借用较暖盒、旧六格梯、较细格或独立留出轨迹的统计端点。两个分母相关测量的思路在此分开，单一二值观测只作数据可用性核对，高秩表的纯度并未测出。

## 复算

从项目根目录运行。以下同时核对 24 个锚片文件的 SHA-256、两份逐根表的根号和抽弦秩、原输入摘要，数值分界用原外向舍入实现。

~~~bash
python3 -B - <<'PY'
import hashlib, json, numpy as np
from scipy.stats import t
from pathlib import Path
p = Path("scalar")
load=lambda name:json.loads((p/name).read_text())
hs=load("mixed_paired_spatial_force_probe_data/sha256.json")
g=load("mixed_paired_spatial_resumed_discrimination.json")
r=load("mixed_paired_spatial_resumed_remainder.json")
assert g["raw_hash_by_old_extra_coupled_folder"]==r["original_input_sha256"]
assert (g["side"],g["time"],g["beta"],g["tree_first_chords"])==(12,6,2.299188,3457)
def mul(x,y):
    s=x[...,0:1]*y[...,0:1]-(x[...,1:]*y[...,1:]).sum(-1,keepdims=True)
    return np.concatenate((s,x[...,0:1]*y[...,1:]+y[...,0:1]*x[...,1:]+np.cross(x[...,1:],y[...,1:])),axis=-1)
def datum(i):
    name=f"root{i:02d}.f64"
    raw=(p/"mixed_paired_fixed_anchor_probe_data"/name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==hs["anchor/"+name]
    z=np.frombuffer(raw,"<f8").reshape(2,2,12,12,12,3,4)
    assert np.max(abs((z*z).sum(-1)-1))<1e-9
    d=[]
    for axis in range(3):
        a,b=(axis+1)%3,(axis+2)%3
        x,y=z[...,a,:],z[...,b,:]
        amp=(mul(x,np.roll(y,-1,axis=4-a))*mul(y,np.roll(x,-1,axis=4-b))).sum(-1)
        spin=np.where(amp>.6,1.,-1.)
        diff=spin[0]-spin[1]
        d.append((diff*np.roll(diff,6,axis=3-axis)).mean()/2)
    return np.mean(d)
def val(z,k):
    return np.array([np.mean(j["fine"]["full"]["coupled_weight_2"][k]) for j in z["roots"]])
assert len(g["roots"])==len(r["roots"])==24
assert all(a["root"]==b["root"]==i and a["rank"]==b["rank"] for i,(a,b) in enumerate(zip(g["roots"],r["roots"])))
C=3457*(val(g,"linear")+val(r,"residual_upper"))
D=np.array([datum(i) for i in range(24)])
J=C-.49*(.01*D-.0001)
print("24 pairs, checksums and ranks verified")
print("d, se",D.mean(),D.std(ddof=1)/np.sqrt(24))
for x in (C,J):
    se=x.std(ddof=1)/np.sqrt(24)
    print("mean, se, working upper",x.mean(),se,x.mean()+t.ppf(.95,23)*se)
import runpy
from scalar.mixed_paired_fractional_scale import Interval as I, odds
from decimal import Decimal as Q
a=I('.4314172')
rr=odds(I('.9382'))
def need(b):
    z=rr.power(1/b)
    return (1+z*z)/(1+z).power(2)
def enc(x,lo,hi):
    assert Q(lo)<x.low<=x.high<Q(hi),(lo,x.low,x.high,hi)
D2=lambda p:p*p-(1-p).power(2)/2
T=(2*(2*(need(I(2))+1)).sqrt()).sqrt()-1
U=a*a/T.sqrt()
enc(T,'.93153423','.93153424')
enc(U,'.19283927','.19283929')
b=I(23)/12
enc(need(b),'.75308','.75309')
enc((1+49*((1-a)/(49*a)).power(b)).power(-2*b*b),'.70903','.70904')
b=I(25)/12
enc(a*a/need(b).power(1/(b*b*b)),'.19278702','.19278704')
for n,lo,hi in ((8,'.2323045','.2323047'),(49,'.1928559','.1928560'),(50,'.1927184','.1927186')):
    enc(a*a+(1-a).power(2)/(n-1),lo,hi)
q=(a*a/I('.1928')).power(2)
f=D2(D2(q))
enc(1-(1-f).power(2)/(2*f*f),'.9390739','.9390740')
seed=runpy.run_path("math_tools/handoffs/2026-12-03/adaptive-seed/seed.py")
print(seed['propagate'](24,512,p='.9382'))
PY
~~~
