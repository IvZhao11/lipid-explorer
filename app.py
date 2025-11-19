import streamlit as st
import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import Draw
from io import BytesIO

# 页面配置
st.set_page_config(page_title="Lipidomics Pro", layout="wide", page_icon="🧬")

# --- 核心工具函数 ---

def fetch_lipidmaps_data(query):
    """
    调用 LipidMaps REST API 获取真实数据。
    API 文档参考: https://www.lipidmaps.org/resources/rest
    这里尝试使用缩写搜索 (Abbreviation search)
    """
    base_url = "https://www.lipidmaps.org/rest/standard/search/abbrev"
    # 构造请求 URL: /abbrev/{query}/all/json
    url = f"{base_url}/{query}/all/json"
    
    try:
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            if data:
                return data
        return None
    except Exception as e:
        return None

def calculate_adducts(exact_mass):
    """计算常见加合物 m/z"""
    try:
        mass = float(exact_mass)
        adducts = {
            # Positive Mode
            "[M+H]+": mass + 1.0078,
            "[M+Na]+": mass + 22.9897,
            "[M+NH4]+": mass + 18.0343,
            # Negative Mode
            "[M-H]-": mass - 1.0078,
            "[M+HCOO]-": mass + 45.0013,
            "[M+OAc]-": mass + 59.0139
        }
        return adducts
    except:
        return {}

def draw_molecule(smiles):
    """使用 RDKit 绘制 2D 结构图"""
    if not smiles:
        return None
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol:
            img = Draw.MolToImage(mol, size=(400, 250))
            return img
    except:
        return None

# --- 页面布局 ---

st.title("🧬 Lipidomics Pro: 实时结构与批量分析")
st.markdown("集成 **LipidMaps API** 与 **RDKit** 实时绘图引擎")

# 使用 Tabs 分离功能
tab1, tab2 = st.tabs(["🔍 单个脂质查询 (API)", "📊 批量 Excel 处理"])

# === 功能 1: 单个查询 ===
with tab1:
    col_input, col_btn = st.columns([3, 1])
    with col_input:
        lipid_query = st.text_input("输入脂质名称 (例如 PC(34:1) 或 TG(52:2))", value="PC(34:1)")
    
    if st.button("搜索并分析", type="primary"):
        with st.spinner(f"正在连接 LipidMaps 数据库检索 {lipid_query}..."):
            results = fetch_lipidmaps_data(lipid_query)
        
        if not results:
            st.error(f"在 LipidMaps 中未找到 '{lipid_query}'。请尝试标准缩写，如 PC(16:0/18:1)。")
        else:
            st.success(f"找到 {len(results)} 个匹配项")
            
            # 如果有多个结果（异构体），展示列表供选择
            # LipidMaps 返回的是列表，通常并没有按照"生物丰度"排序的字段，
            # 这里我们简单地展示出来，让用户看名称选择。
            
            for item in results:
                with st.container():
                    st.markdown("---")
                    c1, c2 = st.columns([1, 2])
                    
                    # 提取数据
                    lm_id = item.get('lm_id', 'N/A')
                    common_name = item.get('common_name', 'Unknown')
                    formula = item.get('formula', '')
                    mass = item.get('exact_mass', 0)
                    smiles = item.get('smiles', '')
                    category = item.get('category', '')
                    
                    with c1:
                        st.subheader(common_name)
                        st.caption(f"ID: {lm_id} | Type: {category}")
                        st.markdown(f"**Formula:** {formula}")
                        st.markdown(f"**Exact Mass:** {mass}")
                        
                        # 计算加合物
                        if mass:
                            st.markdown("**加合物计算 (m/z):**")
                            adds = calculate_adducts(mass)
                            df_adds = pd.DataFrame(list(adds.items()), columns=['Ion', 'm/z'])
                            st.dataframe(df_adds, height=150, hide_index=True)
                            
                        # 外部链接
                        st.markdown(f"[查看 LipidMaps 详情页](https://www.lipidmaps.org/data/LMSDRecord.php?LMID={lm_id})")

                    with c2:
                        if smiles:
                            st.write("**RDKit 实时结构绘图:**")
                            img = draw_molecule(smiles)
                            if img:
                                st.image(img)
                            else:
                                st.warning("无法解析 SMILES 结构")
                        else:
                            st.info("该条目无结构信息")

# === 功能 2: 批量处理 ===
with tab2:
    st.header("批量计算 m/z 与加合物")
    st.markdown("上传包含脂质名称或 Excel 文件，自动计算 m/z。")
    
    uploaded_file = st.file_uploader("上传 Excel/CSV 文件 (需包含 'Lipid' 或 'Abbrev' 列)", type=['xlsx', 'csv'])
    
    if uploaded_file:
        try:
            if uploaded_file.name.endswith('.csv'):
                df = pd.read_csv(uploaded_file)
            else:
                df = pd.read_excel(uploaded_file)
            
            st.write("预览上传数据:", df.head())
            
            # 寻找列名
            target_col = None
            for col in df.columns:
                if "lipid" in col.lower() or "abbrev" in col.lower() or "name" in col.lower():
                    target_col = col
                    break
            
            if not target_col:
                st.error("未找到脂质名称列，请确保列名包含 'Lipid', 'Name' 或 'Abbrev'")
            else:
                if st.button("开始批量计算"):
                    progress_bar = st.progress(0)
                    result_rows = []
                    
                    total = len(df)
                    for i, row in df.iterrows():
                        name = str(row[target_col])
                        # 模拟处理：为了速度，这里假设用户想算基于名称的质量
                        # 真实批量调用 API 可能会很慢且被限流。
                        # 这里的策略是：先尝试 API，如果太慢建议用户仅做质量计算
                        
                        # 为了演示效果，我们调用 API (注意：大量数据会很慢)
                        api_res = fetch_lipidmaps_data(name)
                        
                        res_dict = row.to_dict()
                        
                        if api_res:
                            # 取第一个匹配项
                            best_match = api_res[0] 
                            mass = float(best_match.get('exact_mass', 0))
                            res_dict['Found_Name'] = best_match.get('common_name')
                            res_dict['Exact_Mass'] = mass
                            res_dict['Formula'] = best_match.get('formula')
                            
                            # 计算几个关键加合物
                            adds = calculate_adducts(mass)
                            res_dict['[M+H]+'] = adds.get('[M+H]+')
                            res_dict['[M+HCOO]-'] = adds.get('[M+HCOO]-')
                        else:
                            res_dict['Note'] = "Not Found in LipidMaps"
                        
                        result_rows.append(res_dict)
                        progress_bar.progress((i + 1) / total)
                    
                    final_df = pd.DataFrame(result_rows)
                    st.success("处理完成！")
                    st.dataframe(final_df)
                    
                    # 下载按钮
                    csv = final_df.to_csv(index=False).encode('utf-8')
                    st.download_button(
                        "📥 下载结果 CSV",
                        csv,
                        "lipid_results.csv",
                        "text/csv",
                        key='download-csv'
                    )
                    
        except Exception as e:
            st.error(f"文件处理出错: {e}")
