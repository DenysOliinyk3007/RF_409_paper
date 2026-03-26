###
import pandas as pd 
import numpy as np
###


def filter_samples (collapsed_df, meta_cols, threshold_MAD=3):

    ###
    from scipy import stats
    ###

    df = collapsed_df.copy()
    df = df.reset_index(drop = True)
    
    df_meta = df[meta_cols]
    df_num = df.drop(columns = meta_cols)

    nums = []
    for index, row in df_num.iterrows():
        nums.append(len(row.dropna()))

    median = np.median(nums)
    mad = stats.median_abs_deviation(nums)
    threshold = median - threshold_MAD*mad

    rows_to_remove = []
    for index, row in df_num.iterrows():
        num = len(row.dropna())
        if num < threshold:
            rows_to_remove.append(index)

    df_filt = df_num.drop(index= rows_to_remove)
    df_meta_filt = df_meta.drop(index = rows_to_remove)

    df_final = pd.concat([df_filt, df_meta_filt], axis = 1)

    return df_final


def get_phospho_metadata (collapsed_df, output_path = None):
    
    df = collapsed_df.copy()
    
    meta_cols = ['UPD_seq', 'PTM_localization', 'Protein_group', 'Gene_group', 'PTM_Collapse_key', 'kinase_sequence']

    df_meta = df[meta_cols]

    if df.empty:
        raise ValueError('Meta columns are not present in the dataset')

    if output_path is not None:
        df_meta.to_csv(output_path)
        return
    else:
        return df_meta


def rename_phospho_columns (collapsed_df, name_df, old_name_col = 'Old_cols', new_name_col = 'New_cols'):
    
    df = collapsed_df.copy()

    if (old_name_col not in name_df.columns) or (new_name_col not in name_df.columns):
        raise ValueError('Name columns are not in dataframe')
    
    mapping = name_df.set_index(old_name_col)[new_name_col].to_dict()
    df = df.rename(columns=mapping)

    return df 


def filter_classI_phosphosites (collapsed_df, localization_col = 'PTM_localization', cutoff = 0.75):

    df = collapsed_df.copy()

    if localization_col not in df.columns:
        raise ValueError('Localization column is not in the dataset')

    if df.empty:
        raise ValueError('Dataset is empty')

    df_filtered = df[df[localization_col]>= cutoff]

    return df_filtered


def integrate_phospho_metadata (collapsed_df, legend_df, anchor_col, phospho_id_col = 'PTM_Collapse_key'):

    df = collapsed_df.copy()

    df_meta = get_phospho_metadata(df)

    sample_cols = [col for col in df.columns if col not in df_meta.columns.tolist()]

    df_num = df.set_index(phospho_id_col)[sample_cols].T.reset_index().rename(columns = {'index':anchor_col})


    return df_num.merge(legend_df, on = anchor_col, how = 'right')



def preprocess_phospho_dataset (collapsed_df, 
                                legend_df,
                                name_df,
                                old_name_col = 'Old_cols',
                                new_name_col = 'New_cols', 
                                anchor_col = 'Phospho_id', 
                                phospho_id_col = 'PTM_Collapse_key', 
                                localization_col = 'PTM_localization', 
                                cutoff = 0.75,
                                output_path = None, 
                                filter_by_number = False,
                                threshold_MAD = 3):

    

    ###
    import pandas as pd 
    import numpy as np
    ###

    df = collapsed_df.copy()

    df_filtered = filter_classI_phosphosites(df, localization_col = localization_col, cutoff = cutoff)
    df_renamed = rename_phospho_columns(df_filtered, name_df = name_df, old_name_col = old_name_col, new_name_col=new_name_col)
    df_final = integrate_phospho_metadata(df_renamed, legend_df = legend_df, anchor_col = anchor_col, phospho_id_col = phospho_id_col)
    
    if filter_by_number:
        df_final = filter_samples(df_final, meta_cols = legend_df.columns.tolist(), threshold_MAD = threshold_MAD)
    
    return df_final