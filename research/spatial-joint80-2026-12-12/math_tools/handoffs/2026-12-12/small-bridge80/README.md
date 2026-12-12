# 第 80 轮 · 三轴中心路与真实 Wilson 正桥

取固定紧连通群，李代数非阿贝尔简单，允许任意中心商。三条空间周期 \(L_i\ge4\)，\(L\ge M\ge l\) 为三者的降序。势取原格平坦连接的 \(\operatorname{Tr}\omega(\Delta)-F_0\)。几何上使用极大环面三元组和同一个 Weyl 群作用。只在真实原核下端选择这些平坦路，未假设全部交换三元组均有此表示。

| 文件 | 可直接引用的结论 |
|---|---|
| [GEODESIC](GEODESIC.md) | (K1) 环面与共同 Weyl 商中均取到最短长度。零能定时给 \(T,\ell,\max|\dot\Gamma|\le CL,\ T/S\le CL\)。 |
| [STRICT](STRICT.md) | (K7) 任何两非单位缝合并至少省 \(c\,l/L\)，(K8) 多轴最短长度还严格大于单轴作用的欧氏合长。 |
| [LOWER](LOWER.md) | (K9)–(K10) 任何三轴标号的原物理核正下端及带末缝迹。绝对误差结论到 \(L\le h^{-a},a<1/9\)，相对作用结论到 \(a<1/6\)。 |
| [DIAGONAL](DIAGONAL.md) | (K11) 活跃轴等长、各中心值相同或互逆时，真实同步作用和时长只需一个角积分。 |
| [REARRANGE](REARRANGE.md) | (K12)–(K19) 任意长宽比的标量下端和等号分类。所有取等路沿同一最短余权，各角有唯一的共同半程，允许进度不同。 |
| [CERTIFICATE](CERTIFICATE.md) | (K20)–(K22) 半程质量参数的凸性、任意测试及有限节点证书。(K23) 给不等长 \(SU(2)\) 盒的有理数区间。 |

前两页以及两份标量最短路结果均为有限格上的确定性估计。[第 76 轮 BLOCK](../small-bridge76/BLOCK.md) 的路径积分配合几何定时即可转到实际核。另一方向的谱结论见 [JOINT](../spatial-joint80/JOINT.md)、[AGMON](../spatial-joint80/AGMON.md) 与 [JUMPS](../spatial-joint80/JUMPS.md)。中心标号分裂与中性局域物理质量隙是不同的量。

## 复算

在本目录运行

~~~sh
python3 -B check.py
~~~

只用 Python 标准库及前轮 [roots.py](../small-bridge79/roots.py)。[check.py](check.py) 覆盖热迹乘积与导数、共同 Weyl 作用、根支撑、形状和幂次、数值区间与本地交叉引用。纯整数的 [box.py](box.py) 可以单独运行，三周期 \((4,7,8)\) 按基本表示归一迹给 \(18.268<S<18.349\)，强制同角路则 \(S_{\rm eq}>18.482\)。几何的一般性结论由正文证明，有限算例只对 (K23) 作独立的严格数值断言。

