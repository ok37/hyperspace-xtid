'''
hyperspace
ben demaree 2022
make calls to benchling to check if spacer sequences exist
'''

import os
import requests
import pandas as pd
import ipdb

# set output directory
out_dir = '/out/'

def check_benchling(spacers,
                    benchling_key):
    '''get all spacer entities from benchling and check if any of the designed spacers have the same sequence'''

    if benchling_key is not None:
        # get dataframe of all registered spacers on benchling
        print('Retrieving existing spacer sequences from Benchling...\n')
        BenchlingSpacers = Benchling(benchling_key, )
        benchling_spacers = BenchlingSpacers.get_all_entities_for_schema('spacer sequence')
        benchling_spacer_dict = dict(zip([s.upper() for s in benchling_spacers.loc[:, 'bases']],
                                         [s.upper() for s in benchling_spacers.loc[:, 'name']]))

        # check if designed spacers are registered on benchling
        for s in spacers:
            s.on_benchling = False
            s.benchling_id = 'N/A'
            if s.seq in benchling_spacer_dict:
                s.on_benchling = True
                s.benchling_id = benchling_spacer_dict[s.seq]

    return spacers

# the following code is taken from the benchlingcalls.py function in the analyzeDME repo on the ScribeTX GitHub
# author: Sarah Denny (sjkdenny), 2022

class Benchling:
    """A class to form useful calls to our benchling database.

    Attributes
    ----------
    api_key : str
        API key string used to authenticate to benchling
    schemas : pd.DataFrame
        Dataframe of all schemas in registry
    clean_cols : bool
        False for columns to match benchling exactly, true for cleaned-string conversion

    Methods
    -------
    get_api_key
        Returns the api_key string if stored in filename
    benchling_api_get
        Returns json output of query to benchling
    get_all_registry_schemas
        Returns dataframe of all schemas in registry
    get_id_of_schema
        Returns info on a given schema, where query is plain text
    get_all_entities_for_schema
        Returns a DataFrame of all entities registered for a given schema
    get_subset_entities_for_schema
        Returns a DataFrame of entities for a given schema that are within the supplied list of names
    return_series_per_entity
        Converts json per entity to a pandas series
    return_df_per_entity_list
        Converts list of json per entity to pandas dataframe
    Examples
    --------
    Example 1:
    Get all amino acid sequences for 'Stx or Cas Protein':
    >>> Benchling = benchlingcalls.Benchling('/home/sarah/benchling_api_key.txt', clean_cols=True)
    >>> Benchling.get_all_entities_for_schema('stx or cas protein').head()

                            c-term_nls cleavage_protease fusion_linker  ...             id entityregistryid                                         aminoacids
      name                                                              ...
      cmyc-stx676-cmyc            Cmyc              None          None  ...  prtn_2aa8EW5s           CAS418  MAPAAKRVKLDSRQEIKRINKIRRRLVKDSNTKKAGKTRGPMKTLL...
      cmyc-stx515-cmyc            Cmyc              None          None  ...  prtn_uft5r9Bp           CAS419  MAPAAKRVKLDSRQEIKRINKIRRRLVKDSNTKKAGKTGPMKTLLV...
      cymc_ddd491_zim3_cymc       Cmyc              None          None  ...  prtn_hj28qTNn             None  MAPpaakrvkldSRGGSGGGSAQEIKRINKIRRRLVKDSNTKKAGK...
      stx515                      None              None          None  ...  prtn_U0rmxZGS           CAS069  QEIKRINKIRRRLVKDSNTKKAGKTGPMKTLLVRVMTPDLRERLEN...
      cmyc-stx491-cmyc            Cmyc              None          None  ...  prtn_6n4WyXx1           CAS417  MAPAAKRVKLDSRQEIKRINKIRRRLVKDSNTKKAGKTGPMKTLLV...
    Example 2:
    Get all amplicon and spacer sequences, with columns exactly as in benchling:
    >>> from dmelibs import benchlingcalls
    >>> Benchling = benchlingcalls.Benchling('/home/sarah/benchling_api_key.txt', clean_cols=False)
    >>> amplicon_entities = Benchling.get_all_entities_for_schema('amplicon')
    >>> spacer_entities = Benchling.get_all_entities_for_schema('spacer sequence')

    Save to resources folder

    Example 3:
    Get info on a subset of PCR2 IDs:
    >>> Benchling.get_subset_entities_for_schema('NGS PCR 2', ['PCR7578-7083', 'PCR7579-7084'])

                                amplicon_ms_el coding_sequence_el date_prepped  ...          name            id entityregistryid
      name                                                                      ...
      pcr7579-7084  PASSv1 oSKD283/285 SEQID 1               None   2021-12-16  ...  PCR7579-7084  bfi_QfRRmm2a       NGSPCR7084
      pcr7578-7083  PASSv1 oSKD283/285 SEQID 1               None   2021-12-16  ...  PCR7578-7083  bfi_Ja7elkOM       NGSPCR7083

    """

    def __init__(self, api_key_or_filename, clean_cols=False):
        """Constructs necessary attributes to make calls to Benchling API.

        Parameters
        ----------
        api_key_or_filename : str
            Either the filename containing the api string, or the api string itself
            Obtained from benchling user settings.
        clean_cols : bool
            Set to True if you want column names to be 'cleaned' (lowercase, special characters replaced)

        """

        self.api_key = self.get_api_key(api_key_or_filename)
        self.schemas = self.get_all_registry_schemas()
        self.clean_cols = clean_cols

    def get_api_key(self, api_key_or_filename):
        """
        Returns the api_key string from filename if filename exists.

        Parameters
        ----------
        api_key_or_filename : str
            Either the filename containing the api string, or the api string itself
            Obtained from benchling user settings.

        Returns
        -------
        str
            api key string
        """
        if os.path.exists(os.path.expanduser(api_key_or_filename)):
            with open(os.path.expanduser(api_key_or_filename)) as f:
                return f.read().strip()
        else:
            return api_key_or_filename

    def benchling_api_get(self, body, by_id=False):
        """Get info on structured data in Benchling data warehouse.

        Parameters
        ----------
        body : str
            The requested data query
        by_id : bool
            True for if the request is for a particular entity; False if request is
            for a schema or multiple entities.

        Returns
        -------
        dict
            if by_id is True; single json output

        list
            if by_id is False, list of json outputs
        """
        # TODO change these if they ever change?
        base_url = 'https://scribe.benchling.com/api/v2/'
        headers = {'accept': 'application/json'}
        api_key = self.api_key

        if by_id:
            # when requesting about a single ID
            first_request = base_url + body
            r = requests.get(first_request, headers=headers, auth=(api_key, '')).json()

            return r

        else:
            # when requesting lists
            first_request = base_url + body + '&pageSize=100'
            r = requests.get(first_request, headers=headers, auth=(api_key, '')).json()

            assert len(r) == 2, ('Request returned unexpected length:' +
                                 '\n\tRequest: %s' % first_request +
                                 '\n\tHeaders: %s' % headers +
                                 '\n\tAPI:%s' % api_key)

            key_to_merge = [k for k in list(r.keys()) if k != 'nextToken'][0]
            response = r[key_to_merge]
            next_token = r['nextToken']

            # if multiple requests are needed, use nextToken
            while next_token != '':
                next_request = first_request + '&nextToken=%s' % next_token
                r = requests.get(next_request, headers=headers, auth=(api_key, '')).json()
                response += r[key_to_merge]
                next_token = r['nextToken']

            # return a list of records
            return response

    def get_all_registry_schemas(self, return_archived=False):
        """Return a Dataframe with each row corresponding to a schema in our registry.

        All of the following schema types are included: Custom, DNA Sequence, AA Sequence, Oligos.
        TODO: Enable configuration of additional (or subset) of schema types.

        Parameters
        ----------
        return_archived : bool
            set to True to return archived schemas. default is False.

        Returns
        -------
        DataFrame
            Each row is a schema in our registry, with fields for name, id, and type.
            Indexed by 'Name' cleaned string
        """
        cols = ['name', 'prefix', 'id', 'registry_id', 'type', 'fieldDefinitions', 'contraint', 'containableType',
                'archiveRecord']
        # query api
        schemas = pd.concat([pd.Series(schema) for schema in self.benchling_api_get('entity-schemas?')],
                            axis=1).transpose().reindex(cols, axis=1)

        index = schemas['name'].apply(clean_string)
        schemas.index = index
        # return output including archived
        if return_archived:
            return schemas

        # drop those that are archived
        to_keep = schemas['archiveRecord'].isnull()
        return schemas.loc[to_keep].drop('archiveRecord', axis=1).copy()

    def get_id_of_schema(self, schema_name):
        """Return a series giving info on a given schema name"""
        schemas = self.schemas.copy()
        new_schema_name = clean_string(schema_name)
        if new_schema_name in schemas.index:
            return schemas.loc[new_schema_name]
        else:
            raise ValueError(('Schema name not recognized: %s' % schema_name +
                              '\nExample schema names:\n%s' % schemas['name'].head()))

    def get_subset_entities_for_schema(self, schema_name, entity_names,
                                       return_json=False):
        """Return a dataframe of entities for a given schema name, restricting to
        subset of names in 'entity names'

        Parameters
        ----------
        schema_name : str
            Name of schema, e.g. 'NGS PCR 2' or 'amplicon'
            Not case sensitive (undergoes clean string to match)

        entity_names : list
            List of names.  Restricts results to those that match any of the specified '
            names, aliases, or entity registry IDs, case Sensitive.
        return_json : bool
            If True, returns the query directly, not the DataFrame version

        Returns
        ------
        DataFrame :
            output of benchling query, processed into dataframe
            indexed by cleanstr(entity name), with all fields in 'fields' as well as
            id, registryId, bases (if exist), aminoAcids (if exist)

        OR

        list
             list of unformatted json attributions from benchling query
        """
        schema_info = self.get_id_of_schema(schema_name)
        refined_queries = {'dna_sequence': 'dna-sequences?schemaId={id}',
                           'aa_sequence': 'aa-sequences?schemaId={id}',
                           'custom_entity': 'custom-entities?schemaId={id}'}
        query_return = []

        while entity_names:
            query = (refined_queries[schema_info['type']] +
                     '&names.anyOf.caseSensitive={names}'
                     ).format(id=schema_info['id'], names='%2C'.join(entity_names[:100]))
            entity_names = entity_names[100:]
            query_return += self.benchling_api_get(query)

        if return_json:
            return query_return
        return self.return_df_per_entity_list(query_return)

    def get_all_entities_for_schema(self, schema_name, return_json=False):
        """Return a dataframe of entities for a given schema name"""
        schema_info = self.get_id_of_schema(schema_name)
        refined_queries = {'dna_sequence': 'dna-sequences?schemaId={id}',
                           'aa_sequence': 'aa-sequences?schemaId={id}',
                           'custom_entity': 'custom-entities?schemaId={id}'}
        query = refined_queries[schema_info['type']].format(id=schema_info['id'])
        query_return = self.benchling_api_get(query)
        if return_json:
            return query_return
        return self.return_df_per_entity_list(query_return)

    def return_df_per_entity_list(self, query_return,
                                  additional_fields=['name', 'id', 'entityRegistryId', 'bases', 'aminoAcids']):
        """Return a well formatted pandas df per set of queries returned.

        Parameters
        ----------
        query_return: list
            each list item is a Json output from Benchling API query
        additional_fields: list
            keys in Json output to capture in output series (in addition to 'fields')
            Typically, additional_fields=['name', 'id', 'entityRegistryId', 'bases', 'aminoAcids']

        Returns
        -------
        DataFrame
            Indexes are the record names
            Columns are the concatenated field names + additional field names
        """

        entities_df = pd.concat([self.return_series_per_entity(entity, additional_fields=additional_fields)
                                 for entity in query_return], axis=1).transpose()
        if 'name' in additional_fields:
            entities_df.index = entities_df['name'].apply(clean_string)
        return entities_df

    def return_series_per_entity(self, query, additional_fields=[]):
        """Return a pandas series with entity fields, and additional fields as indicated.

        Parameters
        ----------
        query : dict
            Json output from Benchling API query of a single entity

        additional_fields : list
            list of other field names to include in series, e.g. 'bases'
            will not error if additional field not found in query

        Returns
        -------
        pd.Series
            Series indexed by the cleanstring of the field names
            (plus additional fields), with values equal to the
            query['field']['displayValue'] or query['additional field name']

        """
        series_dict = {}
        for key, record in query['fields'].items():
            val = record['displayValue']
            if val:
                if record['type'] == 'integer':
                    val = int(val)
                elif record['type'] == 'floating_point':  # TODO: not actually sure this works
                    val = float(val)
            series_dict[key] = record['displayValue']

        for additional_field in additional_fields:
            if not additional_field in query.keys():
                continue
            if additional_field in series_dict.keys():
                # do nothing
                print('Field "%s" already added to entity. Not overrwriting' % additional_field)
                continue

            series_dict[additional_field] = query[additional_field]
        new_series = pd.Series(series_dict)
        if self.clean_cols:
            new_series.index = [clean_string(s) for s in new_series.index]
        return new_series

    def get_spacer_target_locations(self, spacer_data, key='assaysch_WHAwzPun'):
        """get the specific Benchling results for spacer target location.

        Parameters
        ----------
        spacer_data : DataFrame
            Records for each spacer that you want to query, that inlcudes columns 'id' to query against.
            Can be generated with the command:
                spacer_data = Benchling.get_subset_entities_for_schema('spacer sequence', ['TG-06-008'])

        key : str
            The schemaId of the  results table for 'Spacer Target'

        """

        entity_names = spacer_data['id'].tolist()
        iternumber = 10
        query_return = []
        while entity_names:
            query = 'assay-results?schemaId={key}&entityIds={ids}'.format(key=key,
                                                                          ids=','.join(entity_names[:iternumber]))
            entity_names = entity_names[iternumber:]
            query_return += self.benchling_api_get(query)

        # query = 'assay-results?schemaId={key}&entityIds={ids}'.format(key=key, ids=','.join(spacer_data['id']))
        # query_return = self.benchling_api_get(query)

        df = self.return_df_per_entity_list(query_return, additional_fields=[])
        return df


def clean_string(my_string):
    """Return a string that is all lowercase, with special characters replaced by underscore"""
    import re
    regex_non_standard = '[^a-zA-Z0-9\-\_]'
    # special operation for '/'
    new_string = my_string.replace('/', '-')
    new_str_list = re.split(regex_non_standard, new_string)

    return '_'.join([s for s in new_str_list if s]).lower()

