# import os
# import pandas as pd
# from pathlib import Path
# import re

# def parse_sdf_file(filepath):
#     """
#     Parse a single SDF file and extract the required information
#     """
#     results = []
    
#     with open(filepath, 'r', encoding='utf-8') as file:
#         content = file.read()
    
#     # Split by $$$$ to get individual molecules
#     molecules = content.split('$$$$')
    
#     for mol in molecules:
#         if not mol.strip():
#             continue
            
#         # Initialize data dictionary
#         data = {
#             'SMILES': '',
#             'Kingdom': '',
#             'Superclass': '',
#             'Class': '',
#             'Subclass': '',
#             'Direct Parent': ''
#         }
        
#         # Extract fields using regex
#         # SMILES
#         smiles_match = re.search(r'> <SMILES>\n(.+)', mol)
#         if smiles_match:
#             data['SMILES'] = smiles_match.group(1).strip()
        
#         # Kingdom
#         kingdom_match = re.search(r'> <Kingdom>\n(.+)', mol)
#         if kingdom_match:
#             data['Kingdom'] = kingdom_match.group(1).strip()
        
#         # Superclass
#         superclass_match = re.search(r'> <Superclass>\n(.+)', mol)
#         if superclass_match:
#             data['Superclass'] = superclass_match.group(1).strip()
        
#         # Class
#         class_match = re.search(r'> <Class>\n(.+)', mol)
#         if class_match:
#             data['Class'] = class_match.group(1).strip()
        
#         # Subclass
#         subclass_match = re.search(r'> <Subclass>\n(.+)', mol)
#         if subclass_match:
#             data['Subclass'] = subclass_match.group(1).strip()
        
#         # Direct Parent
#         direct_parent_match = re.search(r'> <Direct Parent>\n(.+)', mol)
#         if direct_parent_match:
#             data['Direct Parent'] = direct_parent_match.group(1).strip()
        
#         # Only add if we have at least SMILES data
#         if data['SMILES']:
#             results.append(data)
    
#     return results

# def process_all_sdf_files(input_folder, output_file):
#     """
#     Process all SDF files in the input folder and save results to Excel
#     """
#     input_path = Path(input_folder)
#     all_results = []
    
#     # Find all SDF files in the directory
#     sdf_files = list(input_path.glob('*.sdf'))
    
#     if not sdf_files:
#         print(f"No SDF files found in {input_folder}")
#         return
    
#     print(f"Found {len(sdf_files)} SDF files to process...")
    
#     # Process each SDF file
#     for sdf_file in sdf_files:
#         print(f"Processing: {sdf_file.name}")
#         try:
#             results = parse_sdf_file(sdf_file)
#             all_results.extend(results)
#             print(f"  Extracted {len(results)} molecules")
#         except Exception as e:
#             print(f"  Error processing {sdf_file.name}: {str(e)}")
    
#     # Create DataFrame and save to Excel
#     if all_results:
#         df = pd.DataFrame(all_results)
        
#         # Ensure output directory exists
#         output_path = Path(output_file)
#         output_path.parent.mkdir(parents=True, exist_ok=True)
        
#         # Save to Excel
#         df.to_excel(output_file, index=False)
#         print(f"\nResults saved to: {output_file}")
#         print(f"Total molecules processed: {len(all_results)}")
#         print(f"Columns: {list(df.columns)}")
        
#         # Display first few rows as preview
#         print("\nPreview of results:")
#         print(df.head())
#     else:
#         print("No data extracted from any SDF files.")

# def main():
#     # Define input and output paths
#     input_folder = "./6_classify_mols/"
#     output_file = "./6_classify_mols/classyfire_result.xlsx"
    
#     # Check if input folder exists
#     if not os.path.exists(input_folder):
#         print(f"Error: Input folder '{input_folder}' does not exist.")
#         return
    
#     # Process all SDF files
#     process_all_sdf_files(input_folder, output_file)

# if __name__ == "__main__":
#     main()


import os
import pandas as pd
from pathlib import Path
import re

def parse_sdf_file(filepath):
    """
    Parse a single SDF file and extract the required information
    """
    results = []
    
    with open(filepath, 'r', encoding='utf-8') as file:
        content = file.read()
    
    # Split by $$$$ to get individual molecules
    molecules = content.split('$$$$')
    
    for mol in molecules:
        if not mol.strip():
            continue
            
        # Initialize data dictionary
        data = {
            'SMILES': '',
            'Kingdom': '',
            'Superclass': '',
            'Class': '',
            'Subclass': '',
            'Direct Parent': '', 
            'Alternative Parents': '', 
            'Molecular Framework': '', 
            'Substituents': '', 
            'Ancestors': ''
        }
        
        # Extract fields using regex
        # SMILES
        smiles_match = re.search(r'> <SMILES>\n(.+)', mol)
        if smiles_match:
            data['SMILES'] = smiles_match.group(1).strip()
        
        # Kingdom
        kingdom_match = re.search(r'> <Kingdom>\n(.+)', mol)
        if kingdom_match:
            data['Kingdom'] = kingdom_match.group(1).strip()
        
        # Superclass
        superclass_match = re.search(r'> <Superclass>\n(.+)', mol)
        if superclass_match:
            data['Superclass'] = superclass_match.group(1).strip()
        
        # Class
        class_match = re.search(r'> <Class>\n(.+)', mol)
        if class_match:
            data['Class'] = class_match.group(1).strip()
        
        # Subclass
        subclass_match = re.search(r'> <Subclass>\n(.+)', mol)
        if subclass_match:
            data['Subclass'] = subclass_match.group(1).strip()
        
        # Direct Parent
        direct_parent_match = re.search(r'> <Direct Parent>\n(.+)', mol)
        if direct_parent_match:
            data['Direct Parent'] = direct_parent_match.group(1).strip()
        
        alternative_parents_match = re.search(r'> <Alternative Parents>\n(.+)', mol)
        if alternative_parents_match:
            data['Alternative Parents'] = '；'.join(alternative_parents_match.group(1).strip().split('\t'))
        
        molecular_framework_match = re.search(r'> <Molecular Framework>\n(.+)', mol)
        if molecular_framework_match:
            data['Molecular Framework'] = molecular_framework_match.group(1).strip()
        
        substituents_match = re.search(r'> <Substituents>\n(.+)', mol)
        if substituents_match:
            data['Substituents'] = '；'.join(substituents_match.group(1).strip().split('\t'))
        
        ancestors_match = re.search(r'> <Ancestors>\n(.+)', mol)
        if ancestors_match:
            data['Ancestors'] = '；'.join(ancestors_match.group(1).strip().split('\t'))
        
        # Only add if we have at least SMILES data
        if data['SMILES']:
            results.append(data)
    
    return results

def process_all_sdf_files(input_folder, output_file):
    """
    Process all SDF files in the input folder and save results to Excel
    """
    input_path = Path(input_folder)
    all_results = []
    
    # Find all SDF files in the directory
    sdf_files = list(input_path.glob('*.sdf'))
    
    if not sdf_files:
        print(f"No SDF files found in {input_folder}")
        return
    
    print(f"Found {len(sdf_files)} SDF files to process...")
    
    # Process each SDF file
    for sdf_file in sdf_files:
        print(f"Processing: {sdf_file.name}")
        try:
            results = parse_sdf_file(sdf_file)
            all_results.extend(results)
            print(f"  Extracted {len(results)} molecules")
        except Exception as e:
            print(f"  Error processing {sdf_file.name}: {str(e)}")
    
    # Create DataFrame and save to Excel
    if all_results:
        df = pd.DataFrame(all_results)
        
        # Ensure output directory exists
        output_path = Path(output_file)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        # Save to Excel
        df.to_excel(output_file, index=False)
        print(f"\nResults saved to: {output_file}")
        print(f"Total molecules processed: {len(all_results)}")
        print(f"Columns: {list(df.columns)}")
        
        # Display first few rows as preview
        print("\nPreview of results:")
        print(df.head())
    else:
        print("No data extracted from any SDF files.")

def main():
    # Define input and output paths
    input_folder = "./6_classify_mols/"
    output_file = "./6_classify_mols/classyfire_result.xlsx"
    
    # Check if input folder exists
    if not os.path.exists(input_folder):
        print(f"Error: Input folder '{input_folder}' does not exist.")
        return
    
    # Process all SDF files
    process_all_sdf_files(input_folder, output_file)

if __name__ == "__main__":
    main()