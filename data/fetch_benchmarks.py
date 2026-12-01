from tdc.single_pred import CRISPROutcome
import os
os.makedirs('data/raw', exist_ok=True)
df = CRISPROutcome(name='Leenay', label_name='fraction_frameshift').get_data()
df.to_csv('data/raw/leenay_primary_tcell_frameshift.csv', index=False)
print('Saved', len(df), 'rows')
