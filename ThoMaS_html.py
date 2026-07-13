import os
import re
import shutil
import json
import glob

import workflow_common as wfc


def ThoMaS_html_collection_pair(path_compare, setsInfo, protocol, winSize, options):

    path_templates = os.path.join(os.path.dirname(__file__), 'html_templates')

    html_dir = options['MDB_plots_html_dir']

    if not os.path.exists(html_dir):
        raise ValueError('Parent directory %s should exist' % html_dir)

    html_png_path = options['MDB_plots_html_png_path']

    path_specs = os.path.join(path_templates,'html_specs_%s.json' % options['MDB_plots_html_specs'])
    with open(path_specs, 'r') as f:
        specs = json.load(f)

    collectionsPath = os.path.join(options['path_CODE_HOME'], 'collections.csv')
    collectionsCatalogue = wfc.read_CSV_table(collectionsPath)

    collectionHash1 = setsInfo[0]['CollectionHash']
    collectionHash2 = setsInfo[1]['CollectionHash']

    collectionName1 = collectionsCatalogue.loc[collectionsCatalogue['CollectionHash'] == collectionHash1,'Collection'].values[0]
    collectionName2 = collectionsCatalogue.loc[collectionsCatalogue['CollectionHash'] == collectionHash2,'Collection'].values[0]

    collectionProducts1 = collectionsCatalogue.loc[collectionsCatalogue['CollectionHash'] == collectionHash1,'CollectionProducts'].values[0].replace('_',' ')
    collectionProducts2 = collectionsCatalogue.loc[collectionsCatalogue['CollectionHash'] == collectionHash2,'CollectionProducts'].values[0].replace('_',' ')

    SetID = options['SetID']
    platform = setsInfo[0]['Platform']
    sensor = setsInfo[0]['Sensor']
    resolution = setsInfo[0]['Resolution']

    replace = {}
    replace['collection1_tag1'] = collectionName1
    replace['collection2_tag1'] = collectionName2
    replace['collection1_tag2'] = collectionProducts1
    replace['collection2_tag2'] = collectionProducts2
    replace['collection1_tag3'] = collectionHash1
    replace['collection2_tag3'] = collectionHash2
    replace['row_title'] = '%s<br>vs.<br>%s/%s' % (SetID, platform, sensor)

    plot_sets_tags = {}
    plot_sets_tags['quality_flags_screening'] = ''
    plot_sets_tags['plots_global'] = ''
    for p in wfc.splitS(options['MDB_stats_plots_group']):
        plot_sets_tags['plots_%s' % p] = ', clustered by %s' % p

    # Header
    with open(os.path.join(path_templates, 'table_header.html'), 'r') as f:
        table_header = [l.strip('\n') for l in f.readlines()]

    with open(os.path.join(path_templates, 'table_product_row.html'), 'r') as f:
        table_row0 = f.read()

    for subset_type_tag1,subset_type_tag2 in specs['subset_types'].items():

        path_images = os.path.join(path_compare, subset_type_tag1, 'MDB')
        path_images_html = os.path.join(html_png_path, 'compare_collections', os.path.basename(path_compare), subset_type_tag1, 'MDB')
        img_suffix_coll1 = '%s_%s_%s_%sx%s_%s_%s.png' % (platform,collectionHash1,protocol,winSize,winSize,SetID,subset_type_tag2)
        img_suffix_coll2 = '%s_%s_%s_%sx%s_%s_%s.png' % (platform,collectionHash2,protocol,winSize,winSize,SetID,subset_type_tag2)

        for plot_set_tag1,plot_set_tag2 in plot_sets_tags.items():

            replace['col_title'] = subset_type_tag1.replace('_', ' ') + plot_set_tag2

            content = table_header

            plot_switch = False

            output_dir = os.path.join(html_dir,
                                       '_'.join([SetID, platform, sensor, resolution, 'protocol_%s' % protocol,
                                                 '%sx%s' % (winSize, winSize)]),
                                       '%s_vs_%s' % (collectionName1, collectionName2),
                                       subset_type_tag1,plot_set_tag1)

            if os.path.exists(output_dir):
                shutil.rmtree(output_dir)

            os.makedirs(output_dir)

            if plot_set_tag1 == 'quality_flags_screening':
                for qfs_tag1, qfs_tag2 in specs['quality_flags_screening'].items():

                    table_row = table_row0

                    replace['product_tag'] = qfs_tag1
                    replace['path_image_collection1'] = os.path.join(path_images_html,plot_set_tag1,'%s_%s' % (qfs_tag2,img_suffix_coll1))
                    replace['path_image_collection2'] = os.path.join(path_images_html,plot_set_tag1,'%s_%s' % (qfs_tag2,img_suffix_coll2))

                    actual_path_image_collection1 = os.path.join(path_images, plot_set_tag1,'%s_%s' % (qfs_tag2, img_suffix_coll1))
                    actual_path_image_collection2 = os.path.join(path_images, plot_set_tag1,'%s_%s' % (qfs_tag2, img_suffix_coll2))

                    if os.path.exists(actual_path_image_collection1) and os.path.exists(actual_path_image_collection2):
                        plot_switch = True
                        for template_tag,tag in replace.items():
                            table_row = table_row.replace('[%s]' % template_tag.upper(), tag)
                        content = content + [''] + table_row.split('\n')
            else:
                for prod0 in specs['products_singleBand']:
                    if prod0.endswith('[l]'):
                        prod = prod0[:-3]

                        prod_display = specs.get('%s_display_as' % prod)
                        if prod_display is None:
                            prod_display = prod

                        bandsColl1 = wfc.splitS(wfc.fileStruct(setsInfo[0],options).get('%s_bands' % prod))
                        bandsColl2 = wfc.splitS(wfc.fileStruct(setsInfo[1],options).get('%s_bands' % prod))
                        bands_floats = sorted([float(b) for b in list(set(bandsColl1 + bandsColl2))])
                        bands = [str(f) for f in bands_floats]

                        for band in bands:
                            table_row = table_row0
                            replace['product_tag'] = '%s[%s]' % (prod_display, band)
                            replace['path_image_collection1'] = os.path.join(path_images_html, plot_set_tag1,'%s_%s_%s' % (prod, band, img_suffix_coll1))
                            replace['path_image_collection2'] = os.path.join(path_images_html, plot_set_tag1,'%s_%s_%s' % (prod, band, img_suffix_coll2))

                            actual_path_image_collection1 = os.path.join(path_images, plot_set_tag1,'%s_%s_%s' % (prod, band, img_suffix_coll1))
                            actual_path_image_collection2 = os.path.join(path_images, plot_set_tag1,'%s_%s_%s' % (prod, band, img_suffix_coll2))

                            if os.path.exists(actual_path_image_collection1) and os.path.exists(actual_path_image_collection2):
                                plot_switch = True
                                for template_tag, tag in replace.items():
                                    table_row = table_row.replace('[%s]' % template_tag.upper(), tag)
                                content = content + [''] + table_row.split('\n')
                    else:
                        prod = prod0
                        prod_display = specs.get('%s_display_as' % prod)
                        if prod_display is None:
                            prod_display = prod

                        table_row = table_row0
                        replace['product_tag'] = prod_display
                        replace['path_image_collection1'] = os.path.join(path_images_html, plot_set_tag1,'%s_%s' % (prod,img_suffix_coll1))
                        replace['path_image_collection2'] = os.path.join(path_images_html, plot_set_tag1,'%s_%s' % (prod,img_suffix_coll2))

                        actual_path_image_collection1 = os.path.join(path_images, plot_set_tag1,'%s_%s' % (prod, img_suffix_coll1))
                        actual_path_image_collection2 = os.path.join(path_images, plot_set_tag1,'%s_%s' % (prod, img_suffix_coll2))

                        if os.path.exists(actual_path_image_collection1) and os.path.exists(actual_path_image_collection2):
                            plot_switch = True
                            for template_tag, tag in replace.items():
                                table_row = table_row.replace('[%s]' % template_tag.upper(), tag)
                            content = content + [''] + table_row.split('\n')

                for prod,plot_types in specs['products_spectral'].items():
                    prod_display = specs.get('%s_display_as' % prod)
                    if prod_display is None:
                        prod_display = prod

                    for plot_type_tag1, plot_type_tag2 in plot_types.items():
                        replace['product_tag'] = '%s<br>%s' % (prod_display,plot_type_tag1)
                        table_row = table_row0
                        replace['path_image_collection1'] = os.path.join(path_images_html, plot_set_tag1,'%s_%s_%s' % (prod, plot_type_tag2, img_suffix_coll1))
                        replace['path_image_collection2'] = os.path.join(path_images_html, plot_set_tag1,'%s_%s_%s' % (prod, plot_type_tag2, img_suffix_coll2))

                        actual_path_image_collection1 = os.path.join(path_images, plot_set_tag1,'%s_%s_%s' % (prod, plot_type_tag2, img_suffix_coll1))
                        actual_path_image_collection2 = os.path.join(path_images, plot_set_tag1,'%s_%s_%s' % (prod, plot_type_tag2, img_suffix_coll2))

                        if os.path.exists(actual_path_image_collection1) and os.path.exists(actual_path_image_collection2):
                            plot_switch = True
                            for template_tag, tag in replace.items():
                                table_row = table_row.replace('[%s]' % template_tag.upper(), tag)
                            content = content + [''] + table_row.split('\n')


            if plot_switch:
                with open(os.path.join(output_dir, 'index.html'), 'w') as f:
                    f.write('\n'.join(content))