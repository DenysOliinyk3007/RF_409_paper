
def create_confusion_matrix(dataset1, dataset2, suffixes = ('_MaMu', '_top3')):
    ###
    import pandas as pd
    from sklearn.metrics import confusion_matrix
    data1_copy = dataset1.copy()
    data2_dopy = dataset2.copy()
    ###

    merged_df = data1_copy.merge(data2_dopy, how = 'inner', on = 'Run', suffixes = suffixes)

    labels_data1 = merged_df.iloc[:,1]
    labels_data2 = merged_df.iloc[:,2]

    cm = confusion_matrix(labels_data1, labels_data2)
    labels = sorted(labels_data1.unique())
    cm_df = pd.DataFrame(cm, 
                     index=labels,
                     columns=labels)

    return cm_df



def filter_phosphosites(dataset, how = 'all', cutoff = 0.7, condition_col = None):
    ###
    import pandas as pd
    import numpy as np
    ###

    df = dataset.copy()
    if not any('~' in str(col) for col in df.columns):
        raise ValueError('Dataset must be in the following format: Phosphosite as columns, samples as rows.')
        
    
    if (how == 'condition') and (condition_col == None):
        raise ValueError('Please provide the name of condition if you are using condition-based filtering')
    
    meta_cols = [col for col in df.columns if '~' not in col]
    num_cols = [col for col in df.columns if '~' in col]

    if how == 'all':
        df_tmp = df[num_cols].loc[:, (1 - (df[num_cols].isna().sum() / len(df[num_cols]))) >=cutoff]
        df_filtered = pd.concat([df_tmp, df[meta_cols]], axis = 1)
        return df_filtered
    
    elif how == 'condition':
        if not any(condition_col in str(col) for col in df.columns):
            raise ValueError('Condition column is not present in the dataframe.')
        
        presence_dict = {}
        for condition, group in df.groupby(condition_col):
            presence = group[num_cols].notna().sum() / len(group)
            presence_dict[condition] = presence

        presence_df = pd.DataFrame(presence_dict)
        sites_to_keep = presence_df.max(axis = 1) >= cutoff
        cols_to_keep = sites_to_keep[sites_to_keep].index.tolist()

        df_filtered = df[cols_to_keep + meta_cols]

        return df_filtered
    
    else:
        raise ValueError('Please select valid filtering convention: "all" or "condition".')
    


def impute_phosphosites (dataset, n_neighbors = None):
    ###
    from sklearn.impute import KNNImputer
    import pandas as pd
    import numpy as np
    ###
    df = dataset.copy()

    if df.empty:
        raise ValueError('Dataset is empty')
    
    if not df.isna().any().any():
        print('Warning: Dataset does not contain any missing values. Returning original dataset.')
        return df
    
    ###

    if n_neighbors is not None:
        imputer = KNNImputer(n_neighbors = n_neighbors)
    else:
        imputer = KNNImputer(n_neighbors= int(np.sqrt(len(df))))

    all_nan_columns = df.columns[df.isna().all()]

    if len (all_nan_columns) > 0:
        print(
            f"Warning: The following columns have all NaN values and will be dropped: {all_nan_columns}"
        )
        df = df.drop(all_nan_columns, axis=1)

    meta_cols = [col for col in df.columns if '~' not in col]
    num_cols = [col for col in df.columns if '~' in col]
    original_index = df.index

    df_transposed = df[num_cols].T

    df_transposed = pd.DataFrame(imputer.fit_transform(df_transposed), columns = df_transposed.columns.astype(str), index = df_transposed.index)

    df_transposed = df_transposed.T
    df_transposed.index = original_index

    n_missing_after = df_transposed.isna().sum().sum()
    
    if n_missing_after > 0:
        print(f"Warning: {n_missing_after} values still missing after imputation")

    df_imputed = pd.concat([df_transposed, df[meta_cols]], axis = 1)

    return df_imputed


def batch_correction (dataset, correction_col = None):
    ###
    from combat.pycombat import pycombat
    import pandas as pd
    ###

    if correction_col == None:
        raise ValueError('Please provide a column for batch correction')
    
    if correction_col not in dataset.columns:
        raise ValueError('Batch correction column is not found')
    
    df = dataset.copy()

    meta_cols = [col for col in df.columns if '~' not in col]
    num_cols = [col for col in df.columns if '~' in col]

    df_transposed = df[num_cols].T
    df_corrected = pycombat(df_transposed, df[correction_col].tolist())

    df_corrected = df_corrected.T

    df_corrected = pd.concat([df_corrected, df[meta_cols]], axis = 1)

    return df_corrected



def filter_proteins(dataset, meta_cols, how = 'all', cutoff = 0.7, condition_col = None):
    ###
    import pandas as pd
    import numpy as np
    ###

    df = dataset.copy()
    
        
    
    if (how == 'condition') and (condition_col == None):
        raise ValueError('Please provide the name of condition if you are using condition-based filtering')
    
    #meta_cols = [col for col in df.columns if '~' not in col]
    #num_cols = [col for col in df.columns if '~' in col]
    df_num = df.drop(columns = meta_cols)
    df_meta = df[meta_cols]
    if how == 'all':
        df_tmp = df_num.loc[:, (1 - (df_num.isna().sum() / len(df_num))) >=cutoff]
        df_filtered = pd.concat([df_tmp, df_meta], axis = 1)
        return df_filtered
    
    elif how == 'condition':
        if not any(condition_col in str(col) for col in df.columns):
            raise ValueError('Condition column is not present in the dataframe.')
        
        presence_dict = {}
        for condition, group in df.groupby(condition_col):
            presence = df_num.notna().sum() / len(group)
            presence_dict[condition] = presence

        presence_df = pd.DataFrame(presence_dict)
        sites_to_keep = presence_df.max(axis = 1) >= cutoff
        cols_to_keep = sites_to_keep[sites_to_keep].index.tolist()

        df_filtered = df[cols_to_keep + meta_cols]

        return df_filtered
    
    else:
        raise ValueError('Please select valid filtering convention: "all" or "condition".')
    


def impute_proteins (dataset, meta_cols, n_neighbors = None):
    ###
    from sklearn.impute import KNNImputer
    import pandas as pd
    import numpy as np
    ###
    df = dataset.copy()

    if df.empty:
        raise ValueError('Dataset is empty')
    
    if not df.isna().any().any():
        print('Warning: Dataset does not contain any missing values. Returning original dataset.')
        return df
    
    ###

    if n_neighbors is not None:
        imputer = KNNImputer(n_neighbors = n_neighbors)
    else:
        imputer = KNNImputer(n_neighbors= int(np.sqrt(len(df))))

    all_nan_columns = df.columns[df.isna().all()]

    if len (all_nan_columns) > 0:
        print(
            f"Warning: The following columns have all NaN values and will be dropped: {all_nan_columns}"
        )
        df = df.drop(all_nan_columns, axis=1)

    df_num = df.drop(columns = meta_cols)
    df_meta = df[meta_cols]
    original_index = df.index

    df_transposed = df_num.T

    df_transposed = pd.DataFrame(imputer.fit_transform(df_transposed), columns = df_transposed.columns.astype(str), index = df_transposed.index)

    df_transposed = df_transposed.T
    df_transposed.index = original_index

    n_missing_after = df_transposed.isna().sum().sum()
    
    if n_missing_after > 0:
        print(f"Warning: {n_missing_after} values still missing after imputation")

    df_imputed = pd.concat([df_transposed, df_meta], axis = 1)

    return df_imputed




def batch_correction_proteome (dataset, meta_cols, correction_col = None):
    ###
    from combat.pycombat import pycombat
    import pandas as pd
    ###

    if correction_col == None:
        raise ValueError('Please provide a column for batch correction')
    
    if correction_col not in dataset.columns:
        raise ValueError('Batch correction column is not found')
    
    df = dataset.copy()


    meta_cols = [col for col in df.columns if col in meta_cols]
    num_cols = [col for col in df.columns if col not in meta_cols]

    df_num = df[num_cols]
    df_meta = df[meta_cols]

    df_transposed = df_num.T
    df_corrected = pycombat(df_transposed, df[correction_col].tolist())

    df_corrected = df_corrected.T

    df_corrected = pd.concat([df_corrected, df_meta], axis = 1)

    return df_corrected